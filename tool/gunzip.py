"""Stream a (possibly multi-member) gzip file, or a plain file, to stdout."""
import sys
import zlib


def main() -> None:
    out = sys.stdout.buffer
    with open(sys.argv[1], "rb") as handle:
        first = handle.read(1 << 22)
        if first[:2] != b"\x1f\x8b":
            while first:
                out.write(first)
                first = handle.read(1 << 22)
            return
        decomp = zlib.decompressobj(31)
        chunk = first
        while chunk:
            while chunk:
                data = decomp.decompress(chunk)
                if data:
                    out.write(data)
                if decomp.eof:
                    chunk = decomp.unused_data
                    decomp = zlib.decompressobj(31)
                    if chunk and chunk[:1] != b"\x1f":
                        return
                else:
                    chunk = b""
            chunk = handle.read(1 << 22)
        out.write(decomp.flush())


if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:
        pass
