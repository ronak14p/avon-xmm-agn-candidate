# An unclassified X-ray source in XXL South

Ronak Patel · Avon Labs · 18 December 2026

**One archival AGN hypothesis requires spectroscopy.** AVON-Q-J233436-563336 is Gaia DR3 6495789833611932416 at ICRS 353.65162649°, −56.56019279°. 4XMM and XXL already list the source. XXL reports photometric matches. We found no classification in the specific SIMBAD and Milliquas searches documented here. This internal identifier confers no IAU designation or discovery priority. No blazar, quasar, pulsar or magnetar identification is established.

## Reproduce

Run in the release directory with Python 3.14, Poppler, Tectonic and GNU coreutils. The supplied caches support offline analysis. A first Tectonic build may need its package mirror.

```sh
python -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS.txt
.venv/bin/python verify.py --replay
tectonic main.tex
```

Verification recomputes the tables and plots with --replay, compares CSV bytes, checks input digests, validates the coordinate matches and tests published files for private paths and email addresses. Plain verify.py leaves products untouched. Run the checksums on the supplied edition before recompilation. PDF metadata, fonts and tool versions can change PDF hashes. The manuscript is a fixed account of this release.

Run `.venv/bin/python run.py` to regenerate tables and plots. Optional `run.py --fetch` first reissues archived requests into temporary storage and compares the normalized results against this release. Allow several GB for downloads, temporary files and working memory. Later catalog revisions, row reordering and mirror downtime can prevent an exact online replay. The comparison stops at the first discrepancy and leaves the pinned inputs intact.

## Reading the release

- main.pdf and main.tex contain the sample definition, positional tests, figures, results and caveats. The candidate table has one survivor. Its score is an exploratory priority statistic.
- candidates.csv uses text identifiers. Import source_id as a string to preserve all digits. Lowercase ra and dec are Gaia ICRS degrees at J2016.0, equivalent to J2000.0 under the stationary hypothesis. Uppercase RA_ICRS and DE_ICRS are XMM, RAJ2000 and DEJ2000 are AllWISE. Names truncate sexagesimal seconds. Flux8 is 0.2–12 keV in erg cm⁻² s⁻¹. Gaia parallax is in mas and motions are in mas per year. WISE magnitudes are Vega. ABUU means W3 and W4 are limits. The CatWISE color uses motion-fit magnitudes.
- xmm_fields.csv records counts and shifted controls by field. Field 4 returned no 4XMM entries. xmm_screen.csv contains the 565 matches before catalog vetoes. Its final column records exclusions. A clean snapshot search alone would leave two entries. The second fails both the CatWISE crowding and XXL prior redshift checks.
- fields.csv and screen.csv cover the initial five-field eROSITA search. comparisons.csv contains three **excluded** prior photometric AGN selections. MLFlux1 is 0.2–2.3 keV in erg cm⁻² s⁻¹. The GDR3 AGN flag is specific to the Salvato selection outside the Legacy Survey footprint. Its false value cannot override earlier color flags.
- The apparent magnitude, color, likelihood and crowding cuts were developed during exploration. Chance probabilities refer to an infrared neighbor at a position. They do not estimate the probability of the astrophysical class. No spectrum, pixel-level deblending, source-specific X-ray error model or full literature census is supplied.

## Data provenance

manifest.json gives the request URL, UTC download time, raw digest and compressed extract digest for each input. Cache files contain gzip-compressed text. Numeric prefixes follow the field order in the paper. VizieR extracts omit service comments, units and separator lines. Raw table units are available in the linked catalog schemas. A valid VizieR table schema with no returned rows is recorded as a header-only extract. For the two targeted IX/52 searches the cache preserves table boundaries. The public data remain subject to each archive's terms.

- g uses [ESA Gaia DR3 TAP](https://gea.esac.esa.int/tap-server/tap/). w, mq, r90, c75, xm and x use the [VizieR Harvard mirror](https://vizier.cfa.harvard.edu/) for AllWISE II/328, [Milliquas v8](https://cdsarc.cds.unistra.fr/viz-bin/cat/VII/294), [Assef et al. 2018](https://authors.library.caltech.edu/records/687j0-4bs62) J/ApJS/234/23, 4XMM-DR12 IX/68 and Merloni et al. J/A+A/682/A34. cat and xxl use CatWISE2020 II/365 and Chiappetti et al. IX/52 in 10 arcsec cones. Index 0 denotes the retained source and 1 the rejected alternative.
- main, CW2020, GDR3 and LS10 are selected columns for the first five fields from [eROSITA DR1 and Salvato et al. counterparts](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/). FITS null booleans remain blank.
- sim contains rectangular field extracts from the [SIMBAD basic table snapshot](https://huggingface.co/datasets/phanerozoic/SIMBAD) harvested from the Harvard mirror on 28 October 2026, distributed by phanerozoic under ODbL. The pinned Parquet file contained 22,163,492 rows and its SHA-256 matched the repository object digest. Live SIMBAD requests at the retained position timed out. The snapshot supplies the SIMBAD check. The [CDS service notice](https://cds.unistra.fr/) describes mirror limitations. Catalog absence is conditional on coverage and dates.
- atnf uses the database from [ATNF PSRCAT](https://www.atnf.csiro.au/research/pulsar/psrcat/) v2.9.0, with ICRS conversion of ecliptic-only records. mag uses [McGill online Table 1](https://www.physics.mcgill.ca/~pulsar/magnetar/TabO1.csv). Both are position vetoes only.
- Python software is MIT licensed. Original manuscript and figures are CC BY 4.0. Cite the underlying data sources separately.
