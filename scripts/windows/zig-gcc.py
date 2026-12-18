#!/usr/bin/env python3
"""让 zig 充当 x86_64-w64-mingw32-gcc，这样在 macOS 或 Linux 上不装 MinGW 也能生成 Windows 程序。

rustc 会要求链接 MinGW 自带的启动文件和 libgcc；zig 自己提供等价的实现，所以去掉，
栈展开改用 zig 的 libunwind。
"""
import os, subprocess, sys

DROP = {"-lgcc", "-lgcc_s", "-l:libpthread.a", "-lmsvcrt", "-nostartfiles",
        "-Wl,--disable-auto-image-base", "-Wl,--dynamicbase", "-Wl,--high-entropy-va",
        # 在 -Bdynamic 下 zig 只找 .dll，找不到导入库。
        "-Wl,-Bdynamic", "-Wl,-Bstatic"}
START = {"crt2.o", "dllcrt2.o", "rsbegin.o", "rsend.o"}
args = []
for a in sys.argv[1:]:
    if a.startswith("@"):
        args += [l.strip('"').replace("\\\\", "\\") for l in open(a[1:]).read().splitlines()]
    else:
        args.append(a)
args = [a for a in args if a not in DROP and os.path.basename(a) not in START and not a.startswith("--target=")]
# zig 没有 synchronization 这个别名，直接用它指向的系统 DLL。
args = ["-lunwind" if a == "-lgcc_eh" else a for a in args]
args = ["-lapi-ms-win-core-synch-l1-2-0" if a == "-lsynchronization" else a for a in args]
sys.exit(subprocess.call(["zig", "cc", "-target", "x86_64-windows-gnu", *args]))
