# Benchmark tool setup

This note records the comparison software prepared on the Windows benchmark machine. The installed Python stack is isolated in `.bench-env`, which is ignored by Git and is not part of the project runtime dependencies.

## Installed Python stack

The following packages import successfully with Python 3.12.8.

| Package | Version | Purpose |
|---|---:|---|
| `spatialdata` | 0.9.1 | SpatialData model and Zarr-backed elements |
| `napari` | 0.10.1 | Desktop viewer |
| `napari-spatialdata` | 0.7.5 | SpatialData napari plugin |
| `h5py` | 3.16.0 | GEF baseline reader |
| `zarr` | 3.4.2 | OME-Zarr and Zarr access |
| `pyarrow` | 26.0.1 | Parquet object access |

The environment was created with:

```powershell
uv venv .bench-env --python "C:\Users\xuzhougeng\AppData\Local\Programs\Python\Python-3.12.8-Full\python.exe"
uv pip install --python .bench-env\Scripts\python.exe `
  spatialdata napari-spatialdata h5py numpy pandas pyarrow zarr ome-zarr PyQt6
```

Napari requires Qt 6.7 or newer on this installation, so `PyQt6` is used instead of Qt 5. The plugin import was checked with `QT_API=pyqt6` and `QT_QPA_PLATFORM=offscreen`.

## Odon

The official Windows release `v0.1.5` was downloaded from the [Odon GitHub release](https://github.com/alexcoulton/odon/releases/tag/v0.1.5).

- Installer `OdonSetup-0.1.5-windows-x86_64.exe`
- SHA-256 `FDD9508487273C7CE8176D84FF94F17FA227A8C62D13168E74B0576D2F948DF1`
- Local download directory `dist/benchmark-tools/`

Odon 0.1.5 is installed at `C:\Program Files\Odon\odon.exe` and was launched successfully. Adding the real Xenium folder registered three Zarr ROIs. The three Zarr open attempts reported `no multiscales found in dataset attributes`; the morphology TIFF attempt reported a missing OME plane. No successful Odon view was available for an FPS or memory comparison. These errors are retained as native-input compatibility results in [`data/vendor_viewer_benchmark.json`](data/vendor_viewer_benchmark.json).

## StereoMap

The [official StereoMap download page](https://www.stomics.tech/supports/software/stomics-software-download/docs/stereomap-previous-versions.html) exposes a public Windows installer for version 4.3.1.

- Installer `StereoMap_4.3.1.exe`
- Installer size `1,104,392,780` bytes
- SHA-256 `5D7012EC710960BCF6BF4C42F9A78ED47515062B49D3F829467DC70DA08AD48A`
- Installed version `4.3.1.499`
- Installed directory `D:\StereoMap 4`

`D:\StereoMap 4\StereoMap 4.exe` now launches successfully. The real `tissue.gef` opened in Visual Explore. The visual shell appeared in 1.334 s, and the tissue heatmap and gene table were verified by 6.334 s in one run. The raw GEF has no `.stereo` metadata, so Dataset info reported no information from a `.stereo` file. RSS, cold start and FPS were not measured. The installer is not Authenticode-signed, so the hash and official download URL remain retained as provenance.

## Other vendor viewers

Xenium Explorer 4.1.1 is installed at `D:\Program Files\Xenium Explorer 4` and was exercised with the real Xenium sample. It rendered the Images and Cells layers and exposed 4,624 genes in the Transcripts panel. A single warm recent-file reopen was visible in 375 ms. The process RSS could not be read from the current Windows session, so memory and cold-start values remain unreported. The full observation is in [`data/xenium_explorer_benchmark.json`](data/xenium_explorer_benchmark.json).

Loupe Browser is intentionally excluded from this comparison, per the benchmark scope. The benchmark protocol keeps vendor viewers separate because they use platform-specific native data.

## Verification command

```powershell
$env:QT_API = "pyqt6"
$env:QT_QPA_PLATFORM = "offscreen"
& .bench-env\Scripts\python.exe -c "import spatialdata, napari, napari_spatialdata, h5py, zarr; print(spatialdata.__version__, napari.__version__, napari_spatialdata.__version__, h5py.__version__, zarr.__version__)"
```
