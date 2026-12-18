"""列出 Windows 程序依赖的 DLL，确认没有需要另外安装的。用法：python3 imports.py A.exe ..."""
import struct, sys

for path in sys.argv[1:]:
    b = open(path, "rb").read()
    u32 = lambda at: struct.unpack_from("<I", b, at)[0]
    u16 = lambda at: struct.unpack_from("<H", b, at)[0]
    pe = u32(0x3C); opt = pe + 24; first = opt + u16(pe + 20)
    sections = [struct.unpack_from("<4I", b, first + 40 * i + 8) for i in range(u16(pe + 6))]
    at = lambda rva: next(rva - va + raw for size, va, rsize, raw in sections if va <= rva < va + max(size, rsize))
    o, names = at(u32(opt + 120)), []
    while u32(o + 12):
        s = at(u32(o + 12)); names.append(b[s:b.index(0, s)].decode()); o += 20
    print(path, "GUI" if u16(opt + 68) == 2 else "console", *sorted(names, key=str.lower), sep="\n  ")
