# Test Data

Put downloaded files in `data/raw/`. That directory is gitignored.

## Static Reference Stations

You can test the engine on any public GNSS reference station worldwide. Download both the station observation file and the GPS broadcast ephemeris file `BRDC` from the same UTC day. The engine computes receiver coordinates from satellite pseudoranges, so it needs satellite positions and clock offsets from `BRDC` for that exact day.

Archives:
- Europe: https://igs.bkg.bund.de/root_ftp/EUREF/obs/
- Global: https://igs.bkg.bund.de/root_ftp/IGS/obs/
- Satellite orbits `BRDC`: https://igs.bkg.bund.de/root_ftp/IGS/BRDC/

### Ready-to-Download Bundles

Each bundle pairs a 24-hour station observation file with its matching `BRDC` orbit file. Save both files to `data/raw/` with their original filenames.

#### 1. Europe — `WTZR` Wettzell, Germany — Tuesday, 2026-12-01, DOY 335
- Station: https://igs.bkg.bund.de/root_ftp/IGS/obs/2026/335/WTZR00DEU_R_20263350000_01D_30S_MO.crx.gz
- Satellites: https://igs.bkg.bund.de/root_ftp/IGS/BRDC/2026/335/BRDC00IGS_R_20263350000_01D_MN.rnx.gz

#### 2. South America — `AREQ` Arequipa, Peru — Sunday, 2026-12-06, DOY 340
- Station: https://igs.bkg.bund.de/root_ftp/IGS/obs/2026/340/AREQ00PER_R_20263400000_01D_30S_MO.crx.gz
- Satellites: https://igs.bkg.bund.de/root_ftp/IGS/BRDC/2026/340/BRDC00IGS_R_20263400000_01D_MN.rnx.gz

#### 3. Oceania — `ALIC` Alice Springs, Australia — Saturday, 2026-12-12, DOY 346
- Station: https://igs.bkg.bund.de/root_ftp/IGS/obs/2026/346/ALIC00AUS_R_20263460000_01D_30S_MO.crx.gz
- Satellites: https://igs.bkg.bund.de/root_ftp/IGS/BRDC/2026/346/BRDC00IGS_R_20263460000_01D_MN.rnx.gz

### Unpack

Station files ending in `.crx.gz` use gzip and Hatanaka compression. Unpack both `.crx.gz` and `.rnx.gz` into plain `.rnx`:

```bash
pip install hatanaka
python -c "import glob, hatanaka; [hatanaka.decompress_on_disk(f, delete=True) for f in glob.glob('data/raw/*.gz')]"
```

### Run

```bash
cargo run --release -- WTZR --ablation
cargo run --release -- data/raw/AREQ00PER_R_20263400000_01D_30S_MO.rnx data/raw/BRDC00IGS_R_20263400000_01D_MN.rnx --v2 --out results.csv
```

## Android Walk With Google GNSSLogger

Android exposes raw GNSS measurements via Google GNSSLogger.

1. Enable Developer options and turn on **Force full GNSS measurements**.
2. Grant precise location permission.
3. In the Home tab, enable **Log RINEX** and **Keep Screen On**.
4. Record outdoors, then copy the `.26o` file into `data/raw/`.
5. Download `BRDC` from https://igs.bkg.bund.de/root_ftp/IGS/BRDC/ for the same UTC day and unpack it with the command above.

Run single-frequency L1 mode because phone logs use `L1 + L5` instead of `L1 + L2`:

```bash
cargo run --release -- data/raw/your_walk.26o data/raw/BRDC00IGS_R_YYYYDDD0000_01D_MN.rnx --v1 --out walk.csv
```
