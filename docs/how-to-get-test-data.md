# How to Download or Create Test Data

The repository includes small 2-hour sample files in `data/samples/` for Oslo (`OSLS`), Alice Springs (`ALIC`), and Casey Station (`CAS1`). When you want to test full 24-hour data from another station or record your own walk with a phone, use either option below. Put your files in `data/raw/` (gitignored).

## Option 1: Download public reference station files

No account or API key is required. Full 24-hour RINEX observation files and GPS broadcast ephemerides are publicly available over HTTPS from the BKG GNSS Data Center. Inside each archive, open a date folder formatted as `YYYY/DDD/` (day of year, for example `2026/350/`).

- European stations (EPN) — e.g. Oslo (`OSLS`), Tromsø (`TROM`), Warsaw (`JOZ2`):
  https://igs.bkg.bund.de/root_ftp/EUREF/obs/
- Global stations (IGS) — e.g. Australia (`ALIC`), Antarctica (`CAS1`, `MCM4`), Svalbard (`NYA2`):
  https://igs.bkg.bund.de/root_ftp/IGS/obs/
- GPS broadcast ephemerides (`BRDC`) — one global file works for every station on Earth for that day:
  https://igs.bkg.bund.de/root_ftp/IGS/BRDC/

Download both files from the exact same UTC day (same `YYYY/DDD/` folder): one station observation file (e.g. `MCM400ATA_R_20263500000_01D_30S_MO.crx.gz`) and one broadcast orbit file (e.g. `BRDC00IGS_R_20263500000_01D_MN.rnx.gz`).

### Unpack to plain `.rnx`

Station files ending in `.crx.gz` use gzip plus Hatanaka Compact RINEX compression. Python's `hatanaka` package unpacks both `.crx.gz` and `.rnx.gz` in one command:

```bash
pip install hatanaka
python -c "import glob, hatanaka; [hatanaka.decompress_on_disk(f, delete=True) for f in glob.glob('data/raw/*.gz')]"
```

Alternatively, run `gzip -d` followed by `crx2rnx` from RNXCMP.

### Run and compare

```bash
cargo run --release -- MCM4 --ablation
cargo run --release -- path/to/station.rnx path/to/brdc.rnx --v2 --out results.csv
```

`--ablation` runs all 6 cumulative stages from bare GPS L1 SPP to full Phase 2 WLS and prints the ENU error comparison against the station's known coordinates (`APPROX POSITION XYZ` plus `ANTENNA: DELTA H/E/N`).

## Option 2: Record your own walk with Google GNSSLogger

You can record raw satellite measurements outdoors with an Android phone (iOS does not expose raw GNSS measurements to apps).

### 1. Phone setup

1. Install **GNSSLogger** by Google from the Google Play Store.
2. Enable **Developer options** on Android (Settings > About phone > tap Build number 7 times).
3. Inside Developer options, turn on **Force full GNSS measurements** so the GNSS chip does not sleep between epochs.
4. Open GNSSLogger and grant **Precise** location permission (While using the app).

### 2. Settings in the GNSSLogger Home tab

- Keep ON: `Location`, `GNSS Location`, `Measurements`, `GnssStatus`.
- Turn ON: `Log RINEX` (exports a standard `.26o` observation file directly).
- Turn ON: `Keep Screen On` (prevents Android from suspending logging in the background).
- Optional: `Sensors` (records accelerometer, gyroscope, magnetometer, and barometer in the `.txt` log).

### 3. Recording a walk

1. Go outside under open sky and pick an exact starting spot you can return to.
2. Switch to the **Log** tab and tap **Start Log**.
3. Stand still for 30 seconds (hold the phone loosely in your hand or an outer jacket pocket).
4. Walk at a normal pace for 5 to 15 minutes in a loop back to the same starting point.
5. Stand still for 30 seconds again, then tap **Stop & Send**.

### 4. Copy files and fetch matching orbits

Copy the generated `.26o` file (and optionally the `.txt` file, which contains the phone chip's `Fix` positions, signal metrics, and IMU data) into `data/raw/`.

Then download the `BRDC00IGS` broadcast ephemeris file from https://igs.bkg.bund.de/root_ftp/IGS/BRDC/ for the exact same UTC day as your walk, and unpack it to `.rnx` using the `hatanaka` command from Option 1.

### 5. Running and comparing

The parser accepts RINEX 4.x observation files (such as `.26o` from GNSSLogger) including `C1C`, Doppler (`D1C`), and signal strength (`S1C`). Because phones use `L1 + L5` rather than station `L1 + L2`, run in single-frequency L1 mode (`--v1`):

```bash
cargo run --release -- data/raw/your_walk.26o data/raw/BRDC00IGS_R_YYYYDDD0000_01D_MN.rnx --v1 --out walk.csv
```

Kinematic files use `APPROX POSITION XYZ = (0, 0, 0)`, so the CLI skips static ENU error metrics and exports the computed track to `walk.csv`. You can compare loop start vs. end coordinates or compare against the `Fix` rows saved in the companion `.txt` log.
