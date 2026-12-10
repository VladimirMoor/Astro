"""Extract rows for given source_ids from Gaia DR4 bulk VOParquet files on the CDN with HTTP range requests.

Reads each file's footer (row-group min/max of source_id), then only the row groups that can hold the ids.
Usage: pq_extract.py <sizes.txt> <product path under Gaia/gdr4/> <out.csv> <region> [<region> ...] -- <id> [<id> ...]
"""
import io, sys, time, urllib.request
import pyarrow as pa
import pyarrow.compute
import pyarrow.parquet as pq

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"


class HTTPRangeFile(io.RawIOBase):
    def __init__(self, url, size):
        self.url, self.size, self.pos, self.fetched = url, size, 0, 0

    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0: n = self.size - self.pos
        if n == 0 or self.pos >= self.size: return b""
        end = min(self.size, self.pos + n) - 1
        for attempt in range(5):
            try:
                req = urllib.request.Request(self.url, headers={"Range": f"bytes={self.pos}-{end}"})
                data = urllib.request.urlopen(req, timeout=120).read()
                break
            except Exception as e:
                print(f"    retry ({e})", flush=True); time.sleep(5 * (attempt + 1))
        else:
            raise IOError("range read failed")
        self.pos += len(data); self.fetched += len(data)
        return data

    def readinto(self, b):
        d = self.read(len(b)); b[:len(d)] = d; return len(d)


def main():
    args = sys.argv[1:]
    k = args.index("--")
    sizes, product, out, regions = args[0], args[1], args[2], args[3:k]
    ids = sorted(int(x) for x in args[k + 1:])
    files = []
    for line in open(sizes):
        path, size = line.split()
        if any(f"/region={r}/" in path for r in regions):
            files.append((path[2:], int(size)))
    tables = []
    for path, size in files:
        f = HTTPRangeFile(BASE + product + "/" + path, size)
        pf = pq.ParquetFile(f)
        col = pf.schema_arrow.get_field_index("source_id")
        md = pf.metadata
        lo = md.row_group(0).column(col).statistics.min
        hi = md.row_group(md.num_row_groups - 1).column(col).statistics.max
        want = [i for i in range(md.num_row_groups)
                if any(md.row_group(i).column(col).statistics.min <= s <= md.row_group(i).column(col).statistics.max for s in ids)]
        print(f"{path}: source_id {lo}..{hi}, {md.num_row_groups} row groups, want {want}", flush=True)
        for i in want:
            t = pf.read_row_group(i)
            t = t.filter(pa.compute.is_in(t["source_id"], value_set=pa.array(ids, pa.int64())))
            print(f"    row group {i}: {t.num_rows} rows", flush=True)
            if t.num_rows: tables.append(t)
        print(f"    fetched {f.fetched/1e6:.1f} MB", flush=True)
    if tables:
        t = pa.concat_tables(tables)
        df = t.to_pandas()
        df.to_csv(out, index=False)
        print(f"wrote {out}: {len(df)} rows, columns {list(df.columns)}")
    else:
        print("no rows found")


if __name__ == "__main__":
    main()
