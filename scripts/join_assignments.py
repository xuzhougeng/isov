"""Join a second method's assignments into a transcript table using exact IDs.

Requires pyarrow. Both inputs are Parquet. Repeat with the output to add more
methods. SQLite keeps the ID map on disk beside the output for large samples.
"""
import argparse
import os
import sqlite3
import tempfile
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq


def ids(batch, name):
    col = batch.column(name)
    if not (pa.types.is_integer(col.type) or pa.types.is_string(col.type)
            or pa.types.is_large_string(col.type)):
        raise ValueError(f"{name} must be a string or integer, got {col.type}")
    return col.cast(pa.string()).to_pylist()


def join(source, assignments, output, method):
    source, assignments, output = map(Path, (source, assignments, output))
    column = f"assignment_{method}"
    tx = pq.ParquetFile(source)
    other = pq.ParquetFile(assignments)
    if not method.strip() or column.lower() in {n.lower() for n in tx.schema_arrow.names}:
        raise ValueError(f"Missing or duplicate method name {method!r}")
    if "transcript_id" not in tx.schema_arrow.names or not {"transcript_id", "cell_id"} <= set(other.schema_arrow.names):
        raise ValueError("Both files need transcript_id and the assignments also need cell_id")
    if output.exists():
        raise FileExistsError(output)
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        db = sqlite3.connect(Path(temp) / "join.db")
        result = Path(temp) / "output.parquet"
        try:
            db.execute("CREATE TABLE labels (id TEXT PRIMARY KEY CHECK(id != ''), label TEXT) WITHOUT ROWID")
            db.execute("CREATE TABLE seen (id TEXT PRIMARY KEY CHECK(id != '')) WITHOUT ROWID")
            for batch in other.iter_batches(columns=["transcript_id", "cell_id"]):
                db.executemany("INSERT INTO labels VALUES (?, ?)", zip(ids(batch, "transcript_id"), ids(batch, "cell_id")))
            matched = 0
            rows = 0
            schema = tx.schema_arrow.append(pa.field(column, pa.string()))
            db.execute("CREATE TABLE chunk (id TEXT)")
            with pq.ParquetWriter(result, schema, compression="zstd") as writer:
                for batch in tx.iter_batches():
                    keys = ids(batch, "transcript_id")
                    db.execute("DELETE FROM chunk")
                    db.executemany("INSERT INTO chunk VALUES (?)", ((v,) for v in keys))
                    db.execute("INSERT INTO seen SELECT id FROM chunk")
                    labels = []
                    for found, value in db.execute(
                        "SELECT labels.id IS NOT NULL, label FROM chunk "
                        "LEFT JOIN labels USING(id) ORDER BY chunk.rowid"
                    ):
                        matched += found
                        labels.append(value)
                    rows += len(keys)
                    writer.write_batch(pa.RecordBatch.from_arrays(
                        [*batch.columns, pa.array(labels, type=pa.string())], schema=schema
                    ))
            if matched == 0 or matched != other.metadata.num_rows:
                raise ValueError(f"Matched {matched} of {other.metadata.num_rows} supplied IDs. Check sample and ID types.")
        except sqlite3.IntegrityError as exc:
            raise ValueError("Duplicate, null or empty transcript_id. Use unique IDs for both tables.") from exc
        finally:
            db.close()
        # Windows rename refuses existing targets. On POSIX use an exclusive link.
        if os.name == "nt":
            result.rename(output)
        else:
            output.hardlink_to(result)
    return {"column": column, "rows": rows, "matched": matched, "absent": rows - matched}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source")
    p.add_argument("assignments")
    p.add_argument("output")
    p.add_argument("--method", required=True)
    print(join(**vars(p.parse_args())))
