# BRCA Grade Distant Recurrence v2.0.0

Analysis and figure-replay software for the BRCA Grade and Distant Recurrence study. The release contains original code and documentation. Authorized frozen aggregate inputs are required separately to redraw the study figures. Patient-level statistical reproduction was not independently verified for v2.0.0.

## Replaying the figures

Use Python 3.14 and install the pinned [figure dependencies](requirements.txt). From the release root, run the input check first.

```sh
python 09_Figure_Editing_Files/draw_figures.py --check-inputs
python -m pip install -r requirements.txt
python 09_Figure_Editing_Files/draw_figures.py
```

Without the separately authorized source files, the first command lists the missing inputs and exits before producing any figures. The [figure input index](FIGURE_INPUTS.tsv) lists input locations, hashes and affected panels. See the [data access guide](DATA_ACQUISITION_GUIDE.md) for the route to obtain exact frozen inputs. Full replay also requires the frozen display labels used in Figures 1, 4, 5 and Supplementary Figure S1. There is no public download URL for those study-derived inputs in this release.

With all compatible inputs, the plotter writes five main figures and six supplementary figures in PDF, SVG, PNG and TIFF. Arial is preferred, with DejaVu Sans as the runtime fallback. Platform, font and rendering differences may change image pixels.

## Statistical workflow

The [model workflow guide](MODEL_REPRODUCTION_GUIDE.md) explains the archived dependencies and environment limitations. Protected cohort inputs and historical workflow receipts are obtained through separate authorized channels.

## License and citation

[MIT](LICENSE) applies to the authorized original software and technical documentation. [Third-party terms](THIRD_PARTY_LICENSES.md) apply separately. Cite using [CITATION.cff](CITATION.cff); the matching [.zenodo.json](.zenodo.json) is included for future deposit. The archive does not assign a v2.0.0 publication date or DOI. [Historical v1.0.0 release](https://github.com/xxzxxz4/BRCA-Grade-Distant-Recurrence/releases/tag/v1.0.0) · [Historical v1.0.0 archive](https://doi.org/10.5281/zenodo.25067954)
