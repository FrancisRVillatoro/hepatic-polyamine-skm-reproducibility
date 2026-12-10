#!/usr/bin/env python3
"""80-decimal-digit sign audit of the rightmost physical eigenvalue at the final high-SAM checkpoint.

The script parses the decimal SBML inputs directly, sets the exact-zero `dmg` equilibrium state to zero,
re-equilibrates the remaining constrained system at fixed archived mu, forms the physical Jacobian by
multiprecision complex-step differentiation, and restricts dynamics to the compatibility class by exact
coordinate elimination. No null-space magnitude filtering is used.
"""
import xml.etree.ElementTree as ET
from pathlib import Path
import mpmath as mp
import pandas as pd, numpy as np

mp.mp.dps = 80
HERE=Path(__file__).resolve().parent
INPUT=HERE/'inputs'
P2=INPUT/'BIOMD0000000450_url.xml'
P1=INPUT/'BIOMD0000000674_url.xml'

class SBMLMP:
    def __init__(self,path):
        root=ET.parse(path).getroot(); uri=root.tag.split('}')[0].strip('{')
        self.ns={'s':uri,'m':'http://www.w3.org/1998/Math/MathML'}
        self.model=root.find('s:model',self.ns)
        self.comp={e.attrib['id']:mp.mpf(e.attrib.get('size','1')) for e in self.model.findall('./s:listOfCompartments/s:compartment',self.ns)}
        self.spec={}
        for e in self.model.findall('./s:listOfSpecies/s:species',self.ns):
            self.spec[e.attrib['id']]={'name':e.attrib.get('name',''),'init':mp.mpf(e.attrib.get('initialConcentration',e.attrib.get('initialAmount','0'))),'boundary':e.attrib.get('boundaryCondition','false')=='true','constant':e.attrib.get('constant','false')=='true','comp':e.attrib['compartment']}
        self.par={e.attrib['id']:mp.mpf(e.attrib.get('value','0')) for e in self.model.findall('./s:listOfParameters/s:parameter',self.ns)}
        self.func={}
        for fd in self.model.findall('./s:listOfFunctionDefinitions/s:functionDefinition',self.ns):
            lam=list(fd.find('m:math',self.ns))[0]; args=[]; body=None
            for ch in list(lam):
                if ch.tag.split('}')[-1]=='bvar': args.append((list(ch)[0].text or '').strip())
                else: body=ch
            self.func[fd.attrib['id']]=(args,body)
        self.assign={}; self.rate={}
        for r in self.model.findall('./s:listOfRules/*',self.ns):
            body=list(r.find('m:math',self.ns))[0]; typ=r.tag.split('}')[-1]
            (self.assign if typ=='assignmentRule' else self.rate)[r.attrib['variable']]=body
        self.rx=[]
        import collections
        for r in self.model.findall('./s:listOfReactions/s:reaction',self.ns):
            local={p.attrib['id']:mp.mpf(p.attrib.get('value','0')) for p in r.findall('./s:kineticLaw/s:listOfParameters/s:parameter',self.ns)}
            st=collections.defaultdict(mp.mpf)
            for sr in r.findall('./s:listOfReactants/s:speciesReference',self.ns): st[sr.attrib['species']]-=mp.mpf(sr.attrib.get('stoichiometry','1'))
            for sr in r.findall('./s:listOfProducts/s:speciesReference',self.ns): st[sr.attrib['species']]+=mp.mpf(sr.attrib.get('stoichiometry','1'))
            self.rx.append({'id':r.attrib['id'],'body':list(r.find('./s:kineticLaw/m:math',self.ns))[0],'local':local,'st':dict(st)})
        self.dynsp=[s for s,d in self.spec.items() if not d['boundary'] and not d['constant'] and s not in self.assign]
        self.state=self.dynsp+list(self.rate)
    def ev(self,n,e,t=mp.mpf('0')):
        k=n.tag.split('}')[-1]
        if k=='ci': return e[(n.text or '').strip()]
        if k=='cn': return mp.mpf((n.text or '0').strip())
        if k=='csymbol': return t
        if k=='piecewise':
            other=None
            for c in list(n):
                q=c.tag.split('}')[-1]
                if q=='piece':
                    val,cond=list(c)
                    if self.ev(cond,e,t): return self.ev(val,e,t)
                elif q=='otherwise': other=list(c)[0]
            return self.ev(other,e,t)
        if k=='apply':
            c=list(n); op=c[0].tag.split('}')[-1]; a=c[1:]
            if op=='ci':
                f=(c[0].text or '').strip(); vals=[self.ev(x,e,t) for x in a]; names,body=self.func[f]; ee=dict(e); ee.update(zip(names,vals)); return self.ev(body,ee,t)
            v=[self.ev(x,e,t) for x in a]
            if op=='plus': return sum(v,mp.mpf('0'))
            if op=='times':
                z=mp.mpf('1')
                for x in v:z*=x
                return z
            if op=='minus': return -v[0] if len(v)==1 else v[0]-sum(v[1:],mp.mpf('0'))
            if op=='divide': return v[0]/v[1]
            if op=='power': return v[0]**v[1]
            if op=='exp': return mp.exp(v[0])
            if op=='floor': return mp.floor(v[0])
            if op=='leq': return mp.re(v[0])<=mp.re(v[1])
            if op=='and': return all(v)
            raise NotImplementedError(op)
        raise NotImplementedError(k)
    def env(self,y,t=mp.mpf('0'),ov=None):
        e={}; e.update(self.comp); e.update({s:d['init'] for s,d in self.spec.items()}); e.update(self.par); e.update(zip(self.state,y))
        if ov:e.update(ov)
        for _ in range(3):
            for q,n in self.assign.items(): e[q]=self.ev(n,e,t)
        return e
    def flux(self,y,t=mp.mpf('0'),ov=None):
        e=self.env(y,t,ov); z={}
        for r in self.rx:
            ee=dict(e);ee.update(r['local']);z[r['id']]=self.ev(r['body'],ee,t)
        return z
    def y0(self):return [self.spec[n]['init'] if n in self.spec else self.par[n] for n in self.state]

M=SBMLMP(P2); M1=SBMLMP(P1); assert M.state==M1.state
idx={n:i for i,n in enumerate(M.state)}; N=len(M.state)
INV={'cfol':['c_thf','c_5mf','c_2cf','c_1cf','c_10f','c_dhf'],'mfol':['m_thf','m_2cf','m_1cf','m_10f'],'coa':['species_8','species_9']}
REPL={'c_thf':'cfol','m_thf':'mfol','species_9':'coa'}
yref=M1.y0(); target={k:sum((yref[idx[n]] for n in ns),mp.mpf('0')) for k,ns in INV.items()}

def rhs_input(y,mu):
    rho=mp.mpf('0')
    ov={'Vm_MAT1':mp.mpf('260'),'Vm_MAT3':mp.mpf('220'),'parameter_19':mp.mpf('0'),'H2O2':mp.mpf('.01'),'fasting':mp.mpf('1'),'breakfast':mp.mpf('1'),'lunch':mp.mpf('1'),'dinner':mp.mpf('1'),'b_met_basal':mp.mpf('30')*mu}
    e=M.env(y,mp.mpf('0'),ov);fl=M.flux(y,mp.mpf('0'),ov);d={n:mp.mpf('0') for n in M.state}
    for r in M.rx:
        for s,nu in r['st'].items():
            if s in d:d[s]+=nu*fl[r['id']]/M.comp[M.spec[s]['comp']]
    D,S=e['species_4'],e['species_3'];free=1/(1+e['parameter_5']*(D+S));g=mp.mpf('1')
    d['parameter_1']=60*g*e['parameter_7']*free-e['parameter_6']*e['parameter_4']*e['parameter_1']
    d['parameter_2']=60*e['parameter_9']*(1-free)-e['parameter_8']*free*e['parameter_2']
    d['parameter_3']=60*g*e['parameter_11']*free-e['parameter_10']*e['parameter_3']
    d['parameter_4']=e['parameter_13']*(1-1/(1+e['parameter_5']*mp.mpf('.01')*(D+S)))-e['parameter_12']*e['parameter_4']
    return [d[n] for n in M.state]

# load last continuation point exactly as decimal strings
D=pd.read_csv(INPUT/'methionine_palc_physiological_fullstate.csv',dtype=str)
r=D.iloc[-1]; mu=mp.mpf(r['mu']); y0=[mp.mpf(r['x_'+n]) for n in M.state]
scale=[max(abs(v),mp.mpf('1')) for v in y0]
ZERO=idx['dmg']; y0[ZERO]=mp.mpf('0'); UNK=[i for i in range(N) if i!=ZERO]

def unpack(logu):
    y=list(y0)
    for k,i in enumerate(UNK): y[i]=mp.exp(logu[k])
    y[ZERO]=mp.mpf('0')
    return y

def cres(logu):
    y=unpack(logu); rr=rhs_input(y,mu); out=[]
    for i in UNK:
        if i in [idx[s] for s in REPL]:
            # insert conservation equation for the replaced row
            sname=next(s for s in REPL if idx[s]==i); key=REPL[sname]
            out.append((sum((y[idx[n]] for n in INV[key]),mp.mpf('0'))-target[key])/target[key])
        else: out.append(rr[i]/scale[i])
    return out

def jac_cres(logu,h=mp.mpf('1e-50')):
    A=mp.matrix(len(UNK),len(UNK))
    for j in range(len(UNK)):
        z=list(logu);z[j]+=mp.j*h;f=cres(z)
        for i in range(len(UNK)):A[i,j]=mp.im(f[i])/h
    return A

z=[mp.log(y0[i] if y0[i]>0 else mp.mpf('1e-30')) for i in UNK]
for it in range(15):
    f=mp.matrix(cres(z)); fn=max(abs(v) for v in f)
    ytmp=unpack(z); print('newton',it,'res',mp.nstr(fn,8),'SAM',mp.nstr(ytmp[idx['sam']],20))
    if fn<mp.mpf('1e-55'):break
    A=jac_cres(z); dz=mp.lu_solve(A,-f); z=[z[i]+dz[i] for i in range(len(UNK))]
y=unpack(z)
print('final_res',mp.nstr(max(abs(v) for v in cres(z)),20),'SAM',mp.nstr(y[idx['sam']],30),'mu',mp.nstr(mu,30),'dmg',y[ZERO])

# physical Jacobian mp
h=mp.mpf('1e-50');J=mp.matrix(N,N)
for j in range(N):
    yy=list(y);yy[j]+=mp.j*h;f=rhs_input(yy,mu)
    for i in range(N):J[i,j]=mp.im(f[i])/h

# exact-coordinate restriction: dependent vars one per conserved pool; free coords all others
DEP=[idx['c_thf'],idx['m_thf'],idx['species_9']]
FREE=[i for i in range(N) if i not in DEP]
# T N x (N-3), free entries identity, dependent entries -1 for other members in same pool
T=mp.matrix(N,len(FREE)); Ssel=mp.matrix(len(FREE),N)
for k,j in enumerate(FREE):T[j,k]=1;Ssel[k,j]=1
for depname,key in [('c_thf','cfol'),('m_thf','mfol'),('species_9','coa')]:
    di=idx[depname]
    for n in INV[key]:
        ji=idx[n]
        if ji==di:continue
        if ji in FREE:T[di,FREE.index(ji)]=-1
Ared=Ssel*J*T
# high precision eig
vals, ER = mp.eig(Ared,left=False,right=True)
# choose largest real
kk=max(range(len(vals)),key=lambda k: mp.re(vals[k])); lam=vals[kk]
print('mp_lambda_rightmost',mp.nstr(lam,50))
# print nearest few by abs and real
ordabs=sorted(range(len(vals)),key=lambda k:abs(vals[k]))[:8]
for k in ordabs:print('eig_abs',mp.nstr(vals[k],30))
# residual of eigenpair
v=ER[:,kk]
res=Ared*v-lam*v
print('eig_res_inf',mp.nstr(max(abs(res[i]) for i in range(len(res))),20))
# save key values
out=HERE/'multiprecision_tail_sign_result.txt'
out.write_text('final_res='+mp.nstr(max(abs(vv) for vv in cres(z)),50)+'\nSAM='+mp.nstr(y[idx['sam']],50)+'\nmu='+mp.nstr(mu,50)+'\nlambda='+mp.nstr(lam,50)+'\neig_res_inf='+mp.nstr(max(abs(res[i]) for i in range(len(res))),50)+'\n')
