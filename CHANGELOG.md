# Changelog

## Unreleased

- Format version 1.1. Files from 0.2.0 still open, and 0.2.0 opens the new files.
  - A file now says where it comes from: the raw files, the parameters, which of them are only defaults, and how much was left out and why. `isov info` lists it under `provenance`. File names are stored, full paths are not.
  - Exon counts of Stereo-seq GEM and GEF files are kept in `/records/exon`. They used to be dropped without a note.
- `isov validate FILE` checks a file against the format specification and reads every record.
- `examples/format` holds two small reference files for programs that read or write the format.
- A Python package in `python` reads iSOV files and converts them to and from SpatialData. It is not on PyPI yet.
- Cell metadata can be read from an AnnData `.h5ad` file, with `--metadata` and in the viewer. Columns stored as categories stay categories.
- The code is now under the MIT License, and the format specification under CC BY 4.0.
- Saved views can be opened again. **Save view…** used to write a JSON file that nothing could read. Open it, drop it into the window, or pass it to `isov-viewer`. A view now also keeps marker set names, colors, hidden genes, the stain settings, boundary style, metadata coloring and assignment comparison. Views saved by 0.2.0 still open.
- `isov render --view JSON` draws a saved view.
- `isov render` can rotate (`--rotate`), color cells by metadata (`--color-by`) and draw a second outline (`--overlay`).
- `isov render` now draws genes above cell outlines and keeps white outlines on a faint color stain, as the viewer does.
- A view that could not be written is reported instead of being ignored.

## 0.2.0 — 2026-12-20

This release brings the current viewer and importer work into the distributable packages.

- Add native Atera WTA Zarr-folder import, including transcript review, cell assignments and the breast-cancer example.
- Add sample-folder discovery and import for CosMx, MERFISH, Xenium and matrix-based platforms, with registered images, boundaries and cell metadata.
- Add transcript IDs, metadata and assignment comparison, including the `join_assignments.py` helper.
- Add marker sets, metadata coloring, multiple named segmentations, contour and mask styles, custom colors, rotation and runtime language switching.
- Improve import validation, spatial indexing, large-table handling and the real-data comparison tools.

Known limits remain documented in the README. The Windows package is cross-compiled and has not been verified on a separate physical machine. There are no Intel Mac or Linux packages yet, and the packages are unsigned.
