"""Read Twin Builder .sdb transient results (OLE2 container; records = uint32 index + float64, 12 bytes after an 8-byte header)."""
import struct, re
import ole_read
def read_sdb(path):
    st = ole_read.read_ole(path)
    head = st["StSi_TR_0_TR"]
    names = re.findall(rb"[A-Za-z][A-Za-z0-9_.\[\]()]{1,40}", head)
    out = {}
    keys = sorted([k for k in st if re.fullmatch(r"StSi_TR_0_TR_\d+", k)], key=lambda k: int(k.rsplit("_", 1)[1]))
    series = []
    for k in keys:
        d = st[k]; n = (len(d) - 8) // 12
        series.append([struct.unpack_from("<d", d, 8 + 12 * i + 4)[0] for i in range(n)])
    return names, series, keys
if __name__ == "__main__":
    import sys
    names, series, keys = read_sdb(sys.argv[1])
    print("names in header:", [n.decode() for n in names][:30])
    for k, s in zip(keys, series): print(k, len(s), "first", ["%.5g" % x for x in s[:3]], "last", ["%.5g" % x for x in s[-2:]])
