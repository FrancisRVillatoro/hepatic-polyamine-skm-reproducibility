#!/usr/bin/env python3
"""BMB v12 objection 5: generate all 15 figures from verified files, offline.

No hard-coded numerical result arrays, no fallback data, and no recomputation
of the reduced branch inside the plotting program. Fig8 reads the 629 archived
(a,Y,rho,dF) rows directly. Fig1a uses an explicitly derived SBML diagnostic.
Every data selection/aggregation is exported to plot_data/ and recorded in the
provenance manifest. Source artwork is 174 mm wide; fonts are compensated for
insertion at the specified final width (default: 0.98 * 131.85 mm).
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
from typing import Sequence
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from figure_data import FigureInputs, sha256

MM = 1.0 / 25.4
SOURCE_WIDTH_MM = 174.0
DEFAULT_FINAL_WIDTH_MM = 0.98 * 131.85
LINESTYLES = ['-', '--', '-.', ':']
MARKERS = ['o', 's', '^', 'D']
HATCHES = ['///', '\\\\', 'xx', '..']
POLICIES = [('published', 'published'), ('constant-total', 'constant capacity'),
            ('flux-matched', 'flux-matched')]


class Plotter:
    def __init__(self, root: Path, output: Path, final_width_mm: float):
        if not 80 <= final_width_mm <= 190:
            raise ValueError('Final insertion width must be between 80 and 190 mm.')
        self.inputs = FigureInputs(root)
        self.out = output.resolve()
        self.out.mkdir(parents=True, exist_ok=True)
        self.tables = self.out.parent / 'plot_data'
        self.tables.mkdir(exist_ok=True)
        self.scale = final_width_mm / SOURCE_WIDTH_MM
        self.final_width_mm = final_width_mm
        self.provenance = []
        self.segments = []
        self.text_audit = []
        mpl.rcParams.update({
            'font.family': 'sans-serif',
            'font.sans-serif': ['Liberation Sans', 'DejaVu Sans'],
            'font.size': 8.5 / self.scale,
            'axes.labelsize': 9.0 / self.scale,
            'xtick.labelsize': 8.2 / self.scale,
            'ytick.labelsize': 8.2 / self.scale,
            'legend.fontsize': 8.2 / self.scale,
            'axes.titlesize': 8.2 / self.scale,
            'axes.linewidth': 0.8,
            'lines.linewidth': 1.35,
            'lines.markersize': 4.0,
            'hatch.linewidth': 0.8,
            'pdf.fonttype': 42,
            'ps.fonttype': 42,
            'savefig.bbox': None,
            'savefig.pad_inches': 0.0,
        })

    def load(self, name: str) -> pd.DataFrame:
        return self.inputs.csv('data/' + name)

    def export(self, figure: str, panel: str, frame: pd.DataFrame,
               sources: Sequence[str], operation: str) -> pd.DataFrame:
        """Save the exact table passed to plotting (no rounding of numbers)."""
        name = figure + '_' + panel + '.csv'
        dest = self.tables / name
        frame.to_csv(dest, index=False, float_format='%.17g')
        self.provenance.append({
            'figure': figure, 'panel_or_series': panel,
            'sources': [{'path': s, 'sha256': self.inputs.entries[s]['sha256']}
                        for s in sources],
            'operation': operation, 'rows': len(frame), 'columns': list(frame.columns),
            'plotted_table': 'plot_data/' + name, 'plotted_sha256': sha256(dest),
        })
        return frame

    def figure(self, height_mm: float, nrows: int = 1, ncols: int = 1):
        return plt.subplots(nrows, ncols,
                            figsize=(SOURCE_WIDTH_MM * MM, height_mm * MM),
                            layout='constrained', squeeze=False)

    def finish_axis(self, ax, letter: str = '', grid: bool = True):
        ax.tick_params(direction='out', length=3.0, pad=2.5)
        if grid:
            ax.grid(True, alpha=0.18, linewidth=0.6)
        ax.margins(x=0.02)
        if letter:
            # Letter only, outside the data area; Matplotlib embeds the font.
            ax.set_title(letter, loc='left', fontsize=8.2/self.scale, pad=5)

    def runs(self, ax, frame: pd.DataFrame, x: str, y: str, stable: np.ndarray,
             figure: str, panel: str):
        """Plot each contiguous same-stability block separately; never join gaps."""
        frame = frame.reset_index(drop=True)
        stable = np.asarray(stable, dtype=bool)
        if stable.shape != (len(frame),):
            raise ValueError('Stability mask has the wrong length.')
        edges = np.r_[0, 1 + np.flatnonzero(stable[1:] != stable[:-1]), len(stable)]
        seen = {}
        for a, b in zip(edges[:-1], edges[1:]):
            good = bool(stable[a])
            label = 'stable' if good else 'unstable'
            sl = frame.iloc[a:b]
            # All points are retained; only marker density is reduced.
            style = {'color': seen[good]} if good in seen else {}
            line, = ax.plot(sl[x], sl[y], linestyle='-' if good else '--',
                    marker='o' if good else 's',
                    markevery=max(1, len(sl)//7),
                    label=label if good not in seen else '_nolegend_', **style)
            seen[good] = line.get_color()
            self.segments.append({'figure': figure, 'panel': panel,
                                  'stable': good, 'first_row': int(a),
                                  'last_row': int(b-1), 'n_rows': int(b-a),
                                  'joins_noncontiguous_rows': False})

    def save(self, fig, name: str):
        fig.canvas.draw()
        for axnum, ax in enumerate(fig.axes):
            for text in [ax.xaxis.label, ax.yaxis.label, ax.title, ax._left_title,
                         *ax.get_xticklabels(), *ax.get_yticklabels(),
                         ax.xaxis.get_offset_text(), ax.yaxis.get_offset_text()]:
                if text.get_visible() and text.get_text():
                    self.text_audit.append({'figure': name, 'axis': axnum,
                        'text': text.get_text(), 'final_base_pt': text.get_fontsize()*self.scale})
            legend = ax.get_legend()
            if legend:
                for text in legend.get_texts():
                    self.text_audit.append({'figure': name, 'axis': axnum,
                        'text': text.get_text(), 'final_base_pt': text.get_fontsize()*self.scale})
        path = self.out/(name+'.pdf')
        fig.savefig(path, bbox_inches=None,
                    metadata={'Title': name+'; BMB v12 canonical data',
                              'CreationDate': None, 'ModDate': None})
        fig.savefig(self.out/(name+'.png'), dpi=180, bbox_inches=None)
        plt.close(fig)
        return path

    def Fig1(self):
        allp = self.inputs.csv('derived/skm_participation_2006.csv')
        p = allp[allp.participation > 1e-3].sort_values('participation', ascending=False)
        names = {'Vmaxssat': 'Vmax SSAT', 'S': 'Spermine', 'D': 'Spermidine',
                 'P': 'Putrescine', 'SAM': 'SAM', 'Vmaxsamdc': 'Vmax SAMdc',
                 'Vmaxodc': 'Vmax ODC', 'Antz': 'Antizyme'}
        p = p.copy(); p['label'] = p.state.map(names)
        p = self.export('Fig1', 'a', p, ['derived/skm_participation_2006.csv'],
                        'Select participation > 1e-3; sort descending; rename labels only.')
        r = self.load('skm_robustness.csv'); r = r[r.ensemble == 'anchored'].sort_values('factor')
        r = self.export('Fig1', 'b', r, ['data/skm_robustness.csv'], 'Select anchored ensemble; retain all five envelope factors.')
        fig, axs = self.figure(78, ncols=2); a,b = axs[0]
        order = np.arange(len(p))[::-1]
        a.barh(order, p.participation); a.set_yticks(order, p.label)
        a.set_xlabel('Normalized participation factor')
        b.plot(r.factor, r.p_stable, marker='o'); b.set_xscale('log')
        b.set_xticks(r.factor, [f'{v:g}' for v in r.factor]); b.set_ylim(0.94, 1.002)
        b.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        b.set_xlabel('Elasticity envelope factor'); b.set_ylabel('Stable fraction')
        self.finish_axis(a,'a',False); self.finish_axis(b,'b')
        return self.save(fig, 'Fig1')

    def Fig2(self):
        d = self.export('Fig2','abc',self.load('rho_branch.csv'),['data/rho_branch.csv'],
                        'All 101 rows; independent ODC/SAMDC elasticity columns; markers subsampled, lines not subsampled.')
        fig = plt.figure(figsize=(SOURCE_WIDTH_MM*MM,154*MM), layout='constrained')
        gs = fig.add_gridspec(2,2); a=fig.add_subplot(gs[0,:]); b=fig.add_subplot(gs[1,0]); c=fig.add_subplot(gs[1,1])
        for i,(col,label) in enumerate([('SAM_uM','SAM'),('Putrescine_uM','Putrescine'),
                                       ('Spermidine_uM','Spermidine'),('Spermine_uM','Spermine')]):
            a.plot(d.rho,d[col],linestyle=LINESTYLES[i],marker=MARKERS[i],markevery=20,label=label)
        a.set_xlabel(r'Proliferative coordinate $\rho$'); a.set_ylabel(r'Concentration ($\mu$M)'); a.legend(ncol=2,frameon=False)
        b.plot(d.rho,d.spectral_abscissa_per_h,'-o',markevery=20,label=r'Global $\alpha_{\rm sp}$')
        b.plot(d.rho,d.polyamine_pair_real_per_h,'--s',markevery=20,label='Polyamine mode')
        b.set_xlabel(r'Proliferative coordinate $\rho$'); b.set_ylabel(r'Real part (h$^{-1}$)'); b.legend(frameon=False)
        c.plot(d.rho,d.theta_ODCsyn_SAM,'-',label='ODC synthesis')
        c.plot(d.rho,d.theta_SAMDCsyn_SAM,'--',label='SAMDC synthesis')
        c.set_xlabel(r'Proliferative coordinate $\rho$'); c.set_ylabel(r'SAM elasticity $\theta$'); c.legend(frameon=False)
        for ax,l in zip([a,b,c],'abc'): self.finish_axis(ax,l)
        return self.save(fig,'Fig2')

    def Fig3(self):
        fig, axs = self.figure(80,ncols=2)
        for k,(policy,label) in enumerate(POLICIES):
            name=f'mat_control_gains_{policy}.csv'
            d=self.export('Fig3',policy,self.load(name),['data/'+name],'All 21 input rows; G_Met and G_AA plotted without interpolation.')
            for j,col in enumerate(['G_Met','G_AA']):
                axs[0,j].plot(d.rho,d[col],linestyle=LINESTYLES[k],marker=MARKERS[k],markevery=4,label=label)
        for ax,col,l in zip(axs[0],['Met','AA'],'ab'):
            ax.set_xlabel(r'Proliferative coordinate $\rho$'); ax.set_ylabel(r'$G_{\rm '+col+'}$'); ax.legend(frameon=False)
            self.finish_axis(ax,l)
        return self.save(fig,'Fig3')

    def Fig4(self):
        fig,axs=self.figure(94);ax=axs[0,0]
        for k,(policy,label) in enumerate(POLICIES):
            name=f'mat_control_methionine_palc_{policy}.csv'
            d=self.export('Fig4',policy,self.load(name),['data/'+name],'All continuation rows in stored order; no interpolant.')
            ax.plot(d.mu,d.SAM,linestyle=LINESTYLES[k],marker=MARKERS[k],markevery=max(1,len(d)//9),label=label)
        ax.set_yscale('log');ax.set_xlabel(r'Methionine-input multiplier $\mu$');ax.set_ylabel(r'Steady-state SAM ($\mu$M)');ax.legend(frameon=False)
        self.finish_axis(ax);return self.save(fig,'Fig4')

    def Fig5(self):
        d=self.load('sam_asymptotic_conditional_branch.csv')
        p=self.load('sam_asymptotic_summary.csv').iloc[0]
        v=pd.DataFrame({'inverse_SAM':1/d.SAM,'delta_mu':p.mu_inf_fit-d.mu})
        self.export('Fig5','points',v,['data/sam_asymptotic_conditional_branch.csv','data/sam_asymptotic_summary.csv'],'x=1/SAM; y=mu_inf_fit-mu; use archived fit, do not refit.')
        xx=np.geomspace(v.inverse_SAM.min(),v.inverse_SAM.max(),200)
        fit=pd.DataFrame({'inverse_SAM':xx,'delta_mu':p.C_fit*xx**p.p_fit})
        self.export('Fig5','fit',fit,['data/sam_asymptotic_summary.csv','data/sam_asymptotic_conditional_branch.csv'],'Evaluate archived C_fit*x**p_fit on a display grid; not a new fitted result.')
        fig,axs=self.figure(92);ax=axs[0,0]
        ax.loglog(v.inverse_SAM,v.delta_mu,'o',label='conditional equilibria')
        ax.loglog(fit.inverse_SAM,fit.delta_mu,'--',label=f'archived fit, p={p.p_fit:.4f}')
        ax.set_xlabel(r'$1/\mathrm{SAM}$ ($\mu$M$^{-1}$)');ax.set_ylabel(r'$\mu_\infty-\mu$');ax.legend(frameon=False)
        self.finish_axis(ax);return self.save(fig,'Fig5')

    def Fig6(self):
        d=self.export('Fig6','a',self.load('factorial_effects_metabolites.csv'),['data/factorial_effects_metabolites.csv'],'Use archived factorial effects, including archived interaction normalization.')
        s=self.export('Fig6','b',self.load('factorial_effects_stability.csv'),['data/factorial_effects_stability.csv'],'Use archived spectral effects.')
        fig,axs=self.figure(84,ncols=2);a,b=axs[0]
        mets=['SAM','Put','Spd','Spm'];x=np.arange(len(mets));width=0.18
        for i,row in d.iterrows():
            a.bar(x+(i-1.5)*width,row[mets].to_numpy(float),width,label=row.iloc[0],hatch=HATCHES[i],
                  edgecolor=mpl.rcParams['text.color'],linewidth=0.45)
        a.axhline(0,linewidth=0.7,linestyle=':');a.set_xticks(x,mets)
        a.set_ylabel(r'Concentration effect ($\mu$M)');a.legend(ncol=2,frameon=False)
        bars=b.bar(np.arange(len(s)),s.iloc[:,1],edgecolor=mpl.rcParams['text.color'],linewidth=0.45)
        for bar,hatch in zip(bars,HATCHES):bar.set_hatch(hatch)
        b.axhline(0,linewidth=0.7,linestyle=':');b.set_xticks(np.arange(len(s)),s.iloc[:,0])
        b.set_ylabel(r'Spectral-abscissa effect (h$^{-1}$)')
        self.finish_axis(a,'a',False);self.finish_axis(b,'b',False);return self.save(fig,'Fig6')

    def Fig7(self):
        d=self.load('audit_control_sweeps.csv');fig,axs=self.figure(92);ax=axs[0,0]
        for k,(name,label) in enumerate([('original_MAT_only','published MAT reparameterization'),('constant_total_MAT_only','constant nominal MAT capacity')]):
            sub=d[d.name==name].sort_values('r')
            self.export('Fig7',name,sub,['data/audit_control_sweeps.csv'],'Filter by exact control name; sort by r; keep all 21 rows.')
            ax.plot(sub.r,sub.SAM,linestyle=LINESTYLES[k],marker=MARKERS[k],markevery=4,label=label)
        ax.set_xlabel(r'MAT program coordinate $r_M$');ax.set_ylabel(r'SAM ($\mu$M)');ax.legend(frameon=False)
        self.finish_axis(ax);return self.save(fig,'Fig7')

    def Fig8(self):
        # IMPORTANT: archived reduced equilibria, not a second numerical model.
        d=self.load('q3n3_empirical_bifurcation_branch.csv').sort_values('Y',kind='stable').reset_index(drop=True)
        self.export('Fig8','ab',d,['data/q3n3_empirical_bifurcation_branch.csv'],'All 629 archived rows; sort by Y to recover branch order; use archived dF sign; NO interpolation or equilibrium recalculation.')
        checks=self.export('Fig8','full_checks',self.load('q3n3_a2p9_full47D.csv'),['data/q3n3_a2p9_full47D.csv'],'Use the three archived full-system cross-check states at the documented a=2.9.')
        coop=self.export('Fig8','c',self.load('empirical_cooperativity_grid.csv'),['data/empirical_cooperativity_grid.csv'],'Use all 14 archived positive-fold grid entries; group by n_self.')
        fig=plt.figure(figsize=(SOURCE_WIDTH_MM*MM,154*MM),layout='constrained');gs=fig.add_gridspec(2,2)
        a=fig.add_subplot(gs[0,:]);b=fig.add_subplot(gs[1,0]);c=fig.add_subplot(gs[1,1])
        for ax,col,panel in [(a,'Y','a'),(b,'rho','b')]:
            self.runs(ax,d,'a',col,d.dF.to_numpy()<0,'Fig8',panel)
            ax.plot(np.full(len(checks),2.9),checks[col],'x',markersize=6,label='full-system check')
            ax.set_xlabel(r'Self-reinforcement amplitude $a$')
        # One shared legend in (a): a second one in (b) obscures the middle branch.
        a.legend(frameon=False,loc='upper left')
        a.set_ylabel(r'Regulatory state $Y^*$');b.set_ylabel(r'Program activity $\rho^*$')
        for k,(n,sub) in enumerate(coop.groupby('n_self',sort=True)):
            sub=sub.sort_values('q_program')
            c.plot(sub.q_program,sub.E_self_crit,linestyle=LINESTYLES[k],marker=MARKERS[k],label=f'n={n:g}')
        c.set_xlabel(r'Program cooperativity $q$');c.set_ylabel(r'Critical self-gain $E_{\rm self}^{\rm crit}$');c.legend(frameon=False,ncol=2)
        for ax,l in zip([a,b,c],'abc'):self.finish_axis(ax,l)
        return self.save(fig,'Fig8')

    def Fig9(self):
        d=self.load('palc47_branch.csv').sort_values('s',kind='stable').reset_index(drop=True)
        self.export('Fig9','ab',d,['data/palc47_branch.csv'],'All 41 corrected states; order by pseudo-arclength; separate contiguous stable runs.')
        f=self.export('Fig9','folds',self.load('palc47_folds.csv'),['data/palc47_folds.csv'],'Overlay the two independently archived fold markers; do not use them to connect disconnected runs.')
        fig,axs=self.figure(80,ncols=2);a,b=axs[0]
        self.runs(a,d,'a','Y',d.stability.eq('stable').to_numpy(),'Fig9','a')
        a.plot(f.a,f.Y,'x',markersize=6,label='folds');a.set_xlabel(r'Self-reinforcement amplitude $a$');a.set_ylabel(r'Regulatory state $Y$');a.legend(frameon=False)
        b.plot(d.s,d.dom_real,'-o',markevery=4);b.axhline(0,linestyle=':',linewidth=0.7)
        b.set_xlabel('Pseudo-arclength');b.set_ylabel(r'Rightmost physical $\Re\lambda$ (h$^{-1}$)')
        self.finish_axis(a,'a');self.finish_axis(b,'b');return self.save(fig,'Fig9')

    def FigS1(self):
        m=self.load('m_sensitivity_q3n3.csv');m=m[m.n_saddles>=2].sort_values('m')
        r=self.load('rho0_sensitivity_q3n3.csv');r=r[r.n_saddles>=2].sort_values('rho0')
        cusp=self.load('rho0_cusp_q3n3.csv')
        self.export('FigS1','a',m,['data/m_sensitivity_q3n3.csv'],'All valid two-fold entries; no resampling.')
        self.export('FigS1','b',r,['data/rho0_sensitivity_q3n3.csv'],'All valid two-fold entries; exclude absent fold pairs, not replace with zeros.')
        self.export('FigS1','cusp',cusp,['data/rho0_cusp_q3n3.csv'],'Vertical reference from archived reduced-cusp location; not a new cusp certificate.')
        fig,axs=self.figure(80,ncols=2);a,b=axs[0]
        a.plot(m.m,m.E_self_crit,'-o',markevery=5);a.set_xlabel(r'SAM-response exponent $m$');a.set_ylabel(r'Critical self-gain $E_{\rm self}^{\rm crit}$')
        b.plot(r.rho0,r.E_self_crit,'-o',markevery=8);b.axvline(cusp.rho0_cusp.iloc[0],linestyle=':',linewidth=0.8)
        b.set_xlabel(r'Basal target $\rho_0$');b.set_ylabel(r'Critical self-gain $E_{\rm self}^{\rm crit}$')
        self.finish_axis(a,'a');self.finish_axis(b,'b');return self.save(fig,'FigS1')

    def FigS2(self):
        d=self.load('palc47_branch.csv').sort_values('s',kind='stable').reset_index(drop=True)
        t=self.load('tauY_branch_summary.csv').sort_values('tau')
        self.export('FigS2','a',d,['data/palc47_branch.csv'],'All 41 states; contiguous stable/unstable segments, same as Fig9.')
        self.export('FigS2','b',t,['data/tauY_branch_summary.csv'],'All 10 timescales; plot -max_dom_stable and min_dom_unstable as distances from zero.')
        fig,axs=self.figure(80,ncols=2);a,b=axs[0]
        self.runs(a,d,'a','Y',d.stability.eq('stable').to_numpy(),'FigS2','a')
        a.set_xlabel(r'Self-reinforcement amplitude $a$');a.set_ylabel(r'Regulatory state $Y$');a.legend(frameon=False)
        b.loglog(t.tau,-t.max_dom_stable,'o-',label='stable side');b.loglog(t.tau,t.min_dom_unstable,'s--',label='middle branch')
        b.set_xlabel(r'Regulatory timescale $\tau_Y$ (h)');b.set_ylabel(r'Distance to zero (h$^{-1}$)');b.legend(frameon=False)
        self.finish_axis(a,'a');self.finish_axis(b,'b');return self.save(fig,'FigS2')

    def FigS3(self):
        paths=self.load('homotopy_9paths.csv')
        diag=paths[paths.path=='diagonal'].sort_values('s');other=paths[paths.path!='diagonal']
        worst_name=other.groupby('path').alpha.max().idxmax()
        worst=other[other.path==worst_name].sort_values('s')
        env=other.groupby('s',sort=True).alpha.agg(['min','max']).reset_index()
        cube=self.load('control_cube_5x5x5.csv').groupby('rH',sort=True).alpha.agg(['min','max']).reset_index()
        self.export('FigS3','diagonal',diag,['data/homotopy_9paths.csv'],'Select diagonal; all 31 points.')
        self.export('FigS3','worst',worst,['data/homotopy_9paths.csv'],'Choose path with largest sampled alpha, then retain all its points: '+worst_name)
        self.export('FigS3','envelope',env,['data/homotopy_9paths.csv'],'Pointwise min/max over all eight non-diagonal sampled paths; no interpolant.')
        self.export('FigS3','cube',cube,['data/control_cube_5x5x5.csv'],'Min/max over each sampled (rM,rF) plane at fixed rH.')
        fig,axs=self.figure(80,ncols=2);a,b=axs[0]
        a.fill_between(env.s,env['min'],env['max'],alpha=0.18,label='8-path envelope')
        a.plot(diag.s,diag.alpha,'o-',markevery=6,label='diagonal');a.plot(worst.s,worst.alpha,'s--',markevery=6,label='least-stable path')
        a.set_xlabel('Path coordinate $s$');a.set_ylabel(r'Spectral abscissa (h$^{-1}$)');a.legend(frameon=False,loc='lower right')
        b.plot(cube.rH,cube['min'],'o-',label='minimum');b.plot(cube.rH,cube['max'],'s--',label='maximum')
        b.fill_between(cube.rH,cube['min'],cube['max'],alpha=0.18);b.set_xlabel(r'Oxidative-control level $r_H$');b.set_ylabel(r'Spectral abscissa (h$^{-1}$)');b.legend(frameon=False)
        self.finish_axis(a,'a');self.finish_axis(b,'b');return self.save(fig,'FigS3')

    def FigS4(self):
        d=self.export('FigS4','a',self.load('directional_skm_branch.csv'),['data/directional_skm_branch.csv'],'All 11 points; use both archived maximum-elasticity columns.')
        fig,axs=self.figure(80,ncols=2);a,b=axs[0]
        a.semilogy(d.rho,d.max_abs_theta_net,'o-',label='net-flux');a.semilogy(d.rho,d.max_abs_theta_directional,'s--',label='directional')
        a.set_xlabel(r'Continuation coordinate $\rho$');a.set_ylabel(r'Maximum $|\theta|$');a.legend(frameon=False)
        for name,label,mark in [('phys','physiological','o'),('prol','proliferative','x')]:
            fn='directional_pair_metrics_'+name+'.csv';p=self.export('FigS4',name,self.load(fn),['data/'+fn],'All 19 reversible reactions; no rounded/transcribed coordinates.')
            b.loglog(p.cancellation_factor,p.max_abs_theta_net,mark,label=label)
        b.set_xlabel('Cancellation factor');b.set_ylabel(r'Maximum net $|\theta|$');b.legend(frameon=False)
        self.finish_axis(a,'a');self.finish_axis(b,'b');return self.save(fig,'FigS4')

    def FigS5(self):
        fig,axs=self.figure(82,ncols=2);a,b=axs[0]
        for k,(direction,label) in enumerate([('up','increasing a'),('down','decreasing a')]):
            fn='dynamic_hysteresis_'+direction+'_T40000.csv'
            d=self.export('FigS5',direction,self.load(fn),['data/'+fn],'All 5001 integration samples, in stored time order; only markers are subsampled.')
            a.plot(d.a,d.Y,linestyle=LINESTYLES[k],marker=MARKERS[k],markevery=450,label=label)
        f=self.load('palc47_folds.csv');v=self.load('dynamic_switching_convergence.csv')
        v=v.copy();v['inverse_T_1e4_per_h']=1e4/v.T_h
        self.export('FigS5','b',v,['data/dynamic_switching_convergence.csv'],'x=1e4/T_h; original Y=1 switch values, no new event-location calculation.')
        self.export('FigS5','folds',f,['data/palc47_folds.csv'],'Vertical/horizontal reference lines from archived static folds.')
        for val in f.a:a.axvline(val,linestyle=':',linewidth=0.8);b.axhline(val,linestyle=':',linewidth=0.8)
        b.plot(v.inverse_T_1e4_per_h,v.a_up_Y1,'o-',label='up-sweep');b.plot(v.inverse_T_1e4_per_h,v.a_down_Y1,'s--',label='down-sweep')
        a.set_xlabel(r'Self-reinforcement amplitude $a$');a.set_ylabel(r'Regulatory state $Y$');a.legend(frameon=False)
        b.set_xlabel(r'Inverse ramp time ($10^{-4}$ h$^{-1}$)');b.set_ylabel(r'Switching value of $a$');b.legend(frameon=False)
        self.finish_axis(a,'a');self.finish_axis(b,'b');return self.save(fig,'FigS5')

    def FigS6(self):
        d=self.inputs.csv('derived/native_meal_intervals.csv')
        sam=self.inputs.csv('derived/native_meal_plot_samples.csv')
        summary=self.inputs.json('data/native_meal_cycle_summary_v10_2.json')
        self.export('FigS6','a',d,['derived/native_meal_intervals.csv','data/native_meal_cycle_summary_v10_2.json'],'Exact schedule intervals, not step-post of sampled instantaneous input values.')
        self.export('FigS6','b',sam,['derived/native_meal_plot_samples.csv','data/native_meal_cycle_day26_keypoints.csv','data/native_meal_cycle_summary_v10_2.json'],'49 archived half-hour SAM samples plus the separately archived peak. Straight display segments; no fabricated dense trajectory.')
        fig,axs=self.figure(130,nrows=2);a,b=axs[:,0]
        edges=np.r_[d.start_h.to_numpy(),d.end_h.iloc[-1]]
        a.stairs(d.aa_input,edges,baseline=None,label='native input')
        a.axhline(summary['sustained_eta_boundary'],linestyle='--',linewidth=1,label=r'sustained boundary $\eta_\infty$')
        a.set_ylabel('AA multiplier');a.legend(frameon=False)
        b.plot(sam.daytime_h,sam.SAM_uM,'-o',markevery=1,markersize=2)
        b.set_xlabel('Time of day (h)');b.set_ylabel(r'SAM ($\mu$M)')
        for ax,l in [(a,'a'),(b,'b')]:
            ax.set_xlim(0,24);ax.set_xticks(np.arange(0,25,3));self.finish_axis(ax,l)
        return self.save(fig,'FigS6')

    def run(self, names: Sequence[str]) -> list[Path]:
        paths=[]
        for name in names:
            paths.append(getattr(self,name)());print('wrote',paths[-1],flush=True)
        manifest={'canonical_release':self.inputs.meta['release'],'canonical_commit':self.inputs.meta['commit'],
                  'source_width_mm':SOURCE_WIDTH_MM,'final_insertion_width_mm':self.final_width_mm,
                  'target_scale':self.scale,'generator_sha256':sha256(Path(__file__)),
                  'figures':[{'name':p.stem,'sha256':sha256(p)} for p in paths],
                  'data_lineage':self.provenance,'contiguous_segments':self.segments,
                  'derived_inputs':getattr(self.inputs,'derived',None)}
        (self.out.parent/'FIGURE_PROVENANCE.json').write_text(json.dumps(manifest,indent=2)+'\n')
        pd.DataFrame(self.text_audit).to_csv(self.out.parent/'reports'/'artist_font_sizes.csv',index=False)
        return paths


FIGURES=[f'Fig{i}' for i in range(1,10)]+[f'FigS{i}' for i in range(1,7)]
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-root',type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument('--output-dir',type=Path)
    parser.add_argument('--final-width-mm',type=float,default=DEFAULT_FINAL_WIDTH_MM)
    parser.add_argument('--figures',nargs='+',choices=FIGURES,default=FIGURES)
    args=parser.parse_args()
    output=args.output_dir or args.input_root/'figures'
    (output.resolve().parent/'reports').mkdir(exist_ok=True,parents=True)
    Plotter(args.input_root,output,args.final_width_mm).run(args.figures)
