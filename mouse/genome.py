"""Random access to UCSC twoBit files. Coordinates supplied to seq() are BED start and end."""

import mmap, struct, bisect


class TwoBit:
    def __init__(self, path):
        self.f = path.open("rb")
        d = self.d = mmap.mmap(self.f.fileno(), 0, access=mmap.ACCESS_READ)
        self.fmt = fmt = ">" if d[:4] == bytes.fromhex("1a412743") else "<"
        magic, ver, total, empty = struct.unpack_from(fmt + "4I", d)
        if magic != 0x1A412743 or ver != 0:
            raise ValueError("Not a standard twoBit file")
        self.data = {}
        i = 16
        for _ in range(total):
            n = d[i]
            name = d[i + 1 : i + 1 + n].decode()
            i += 1 + n
            o = struct.unpack_from(fmt + "I", d, i)[0]
            i += 4
            size, num = struct.unpack_from(fmt + "II", d, o)
            o += 8
            starts = struct.unpack_from(fmt + str(num) + "I", d, o)
            o += num * 4
            widths = struct.unpack_from(fmt + str(num) + "I", d, o)
            o += num * 4
            masks = struct.unpack_from(fmt + "I", d, o)[0]
            o += 8 + masks * 8
            if o + (size + 3) // 4 > len(d):
                raise ValueError("Incomplete twoBit file")
            self.data[name] = (size, o, starts, [x + y for x, y in zip(starts, widths)])

    def seq(self, chrom, start, end):
        size, o, s, e = self.data[chrom]
        if not 0 <= start <= end <= size:
            raise ValueError((chrom, start, end))
        i = bisect.bisect_right(e, start)
        if i < len(s) and s[i] < end:
            return "N" * (end - start)
        return "".join(
            "TCAG"[(self.d[o + p // 4] >> (6 - 2 * (p % 4))) & 3]
            for p in range(start, end)
        )
