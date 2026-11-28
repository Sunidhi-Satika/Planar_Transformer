"""Minimal reader for OLE2 compound documents (MS-CFB), enough to open Twin Builder .sdb files. No third-party packages."""
import struct
def read_ole(path):
    b = open(path, "rb").read()
    assert b[:8] == bytes.fromhex("D0CF11E0A1B11AE1"), "not OLE2"
    sec_shift = struct.unpack_from("<H", b, 30)[0]; mini_shift = struct.unpack_from("<H", b, 32)[0]
    ssz = 1 << sec_shift; msz = 1 << mini_shift
    n_fat, dir_start, _, mini_cutoff, mini_start, n_mini, difat_start, n_difat = struct.unpack_from("<I", b, 44)[0], struct.unpack_from("<I", b, 48)[0], 0, struct.unpack_from("<I", b, 56)[0], struct.unpack_from("<I", b, 60)[0], struct.unpack_from("<I", b, 64)[0], struct.unpack_from("<I", b, 68)[0], struct.unpack_from("<I", b, 72)[0]
    sec = lambda i: b[(i + 1) * ssz:(i + 2) * ssz]
    difat = list(struct.unpack_from("<109I", b, 76))
    s = difat_start
    for _ in range(n_difat):
        d = struct.unpack("<%dI" % (ssz // 4), sec(s)); difat += list(d[:-1]); s = d[-1]
    fat = []
    for i in difat:
        if i < 0xFFFFFFFA: fat += list(struct.unpack("<%dI" % (ssz // 4), sec(i)))
    def chain(start, fat_):
        out = []; s = start
        while s < 0xFFFFFFFA and len(out) < 10**7:
            out.append(s); s = fat_[s]
        return out
    def stream(start, size, fat_, getsec):
        return b"".join(getsec(i) for i in chain(start, fat_))[:size]
    dirdata = b"".join(sec(i) for i in chain(dir_start, fat))
    entries = []
    for k in range(len(dirdata) // 128):
        e = dirdata[k * 128:(k + 1) * 128]
        nlen = struct.unpack_from("<H", e, 64)[0]
        name = e[:max(nlen - 2, 0)].decode("utf-16le", "ignore")
        typ = e[66]; start = struct.unpack_from("<I", e, 116)[0]; size = struct.unpack_from("<Q", e, 120)[0]
        entries.append((name, typ, start, size))
    root = entries[0]
    ministream = stream(root[2], root[3], fat, sec) if root[3] else b""
    minifat = []
    for i in chain(mini_start, fat) if mini_start < 0xFFFFFFFA else []:
        minifat += list(struct.unpack("<%dI" % (ssz // 4), sec(i)))
    msec = lambda i: ministream[i * msz:(i + 1) * msz]
    out = {}
    for name, typ, start, size in entries:
        if typ == 2:
            out[name] = stream(start, size, minifat, msec) if size < mini_cutoff else stream(start, size, fat, sec)
    return out
if __name__ == "__main__":
    import sys
    st = read_ole(sys.argv[1])
    for k, v in st.items(): print(repr(k), len(v))
