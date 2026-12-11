# varlociraptor-inspect

Visual inspection of Varlociraptor VCF records.

## Usage

Paste your Varlociraptor VCF record into the text box and click **Inspect**.

## Direct URL Link Functionality

You can link directly to a visualization by encoding VCF data as URL parameters.

**Parameters:**
- `PROB_<event>` — Event probability in PHRED scale (e.g. `PROB_SOMATIC=2.5`)
- `AFD_<sample>` — Allele frequency distribution (e.g. `AFD_tumor=0.0=0.01,0.5=10.5`)
- `OBS_<sample>` — Observation string (e.g. `OBS_tumor=31Rv.p.+**..`)

**Example:**

http://localhost:8501/?PROB_SOMATIC=2.5&PROB_GERMLINE=4.6&AFD_tumor=0.0=0.01,0.1=10.5&OBS_tumor=31Rv.p.+**..

This will immediately render the visualizations without needing to paste any VCF data manually.


## Run locally (offline)

Each release has a zip file, `varlociraptor-inspect-local.zip`, that contains the app together with everything it needs to run (no internet connection is required, also not for the first start).

1. Download `varlociraptor-inspect-local.zip` from the [latest release](https://github.com/varlociraptor/varlociraptor-inspect/releases/latest) and unpack it.
2. Start a local web server in the unpacked folder:
   ```bash
   cd varlociraptor-inspect-local
   python3 -m http.server 8000
   ```
3. Open <http://localhost:8000> in your browser.

Opening `index.html` directly (a `file://` address) does not work, because browsers do not allow the app to load its files that way. Any other static web server works as well.

To build the zip yourself, run `python3 scripts/build_offline.py` (needs `npm` and internet access). It is written to `dist/`.

## License

MIT, see [LICENSE](LICENSE).