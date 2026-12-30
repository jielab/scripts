# zlib headers

Unmodified zlib 1.3.1 public headers from Debian zlib1g-dev. The upstream copyright and redistribution terms are in `include/zlib.h`. See [zlib](https://zlib.net/). No compiled library is included.

The Linux and WSL build entry in `../0os.sh` uses these headers with the installed zlib runtime. To select a complete installation, set `ZLIB_ROOT` to its prefix. For split installations, set `ZLIB_INCLUDE_DIR` and `ZLIB_LIBRARY_DIR`. Run `bash 0f/0os.sh --check-zlib` from the repository root to compile and run compression and decompression probes. The setup performs no downloads.
