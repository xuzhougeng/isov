"""Read iSOV files, and convert them to and from SpatialData."""

from ._read import IsovFile, open  # noqa: A004

__version__ = "0.2.0"
__all__ = ["IsovFile", "open", "to_anndata", "to_spatialdata", "from_spatialdata"]


def to_anndata(path, cells=None):
    """Cell metadata of one boundary layer as AnnData. See :func:`isov._convert.to_anndata`."""
    from ._convert import to_anndata

    return to_anndata(path, cells)


def to_spatialdata(path, *, expression=True, images=None, cells=None):
    """An iSOV file as SpatialData, in micrometers. See :func:`isov._convert.to_spatialdata`."""
    from ._convert import to_spatialdata

    return to_spatialdata(path, expression=expression, images=images, cells=cells)


def from_spatialdata(sdata, path, **options):
    """Write SpatialData to an iSOV file. See :func:`isov._convert.from_spatialdata`."""
    from ._convert import from_spatialdata

    return from_spatialdata(sdata, path, **options)
