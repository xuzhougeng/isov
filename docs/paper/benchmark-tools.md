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

The installer did not complete in the unattended benchmark session. Both silent argument forms tested (`/S` and Inno Setup's `/VERYSILENT`) left the process waiting and created no installation directory. The installer remains available for an interactive installation before the Odon viewer run. Odon is therefore recorded as downloaded, not installed or benchmarked.

## Vendor viewers

Xenium Explorer, Loupe Browser and StereoMap do not have public packages in the configured Windows package catalog. Their comparison rows remain pending a native installer or an already licensed installation. The benchmark protocol keeps these viewers separate because they use platform-specific native data.

## Verification command

```powershell
$env:QT_API = "pyqt6"
$env:QT_QPA_PLATFORM = "offscreen"
& .bench-env\Scripts\python.exe -c "import spatialdata, napari, napari_spatialdata, h5py, zarr; print(spatialdata.__version__, napari.__version__, napari_spatialdata.__version__, h5py.__version__, zarr.__version__)"
```
