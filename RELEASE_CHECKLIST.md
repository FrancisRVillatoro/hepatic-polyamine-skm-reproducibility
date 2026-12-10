# GitHub to Zenodo release checklist for v1.0.2

The release object contains code, SBML inputs, numerical data, and reproducibility
metadata only. It contains no article or Online Resource.

## 1. Verify the release commit

From a clean checkout:

```bash
python code/verify_release.py
python code/run_v1_0_2_audits.py --dry-run
```

## 2. Create GitHub release v1.0.2

```bash
git tag -a v1.0.2 -m "Reproducibility release accompanying the revised article"
git push origin v1.0.2
```

Create a GitHub Release for tag `v1.0.2` with the text of `GITHUB_RELEASE_v1.0.2.md`.

## 3. Verify the Zenodo archive

After Zenodo imports the GitHub release, check the version (`v1.0.2`), the
author, title, ORCID, and MIT license, the three BioModels SBML inputs, and the
absence of manuscript files. Record the new version DOI. The concept DOI remains
`10.5281/zenodo.22162042`, which `CITATION.cff` already cites, so the tagged
release needs no later metadata commit.
