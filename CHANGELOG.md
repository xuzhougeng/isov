# Changelog

## 0.2.0 — 2026-12-20

This release brings the current viewer and importer work into the distributable packages.

- Add native Atera WTA Zarr-folder import, including transcript review, cell assignments and the breast-cancer example.
- Add sample-folder discovery and import for CosMx, MERFISH, Xenium and matrix-based platforms, with registered images, boundaries and cell metadata.
- Add transcript IDs, metadata and assignment comparison, including the `join_assignments.py` helper.
- Add marker sets, metadata coloring, multiple named segmentations, contour and mask styles, custom colors, rotation and runtime language switching.
- Improve import validation, spatial indexing, large-table handling and the real-data comparison tools.

Known limits remain documented in the README. The Windows package is cross-compiled and has not been verified on a separate physical machine. There are no Intel Mac or Linux packages yet, and the packages are unsigned.
