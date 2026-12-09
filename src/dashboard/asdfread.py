"""Minimal ASDF block reader (lz4) so images can be read without the asdf package."""
import struct
def lz4_block(src, usize):
    dst = bytearray(usize); si = 0; di = 0; n = len(src)
    while si < n:
        tok = src[si]; si += 1
        ll = tok >> 4
        if ll == 15:
            while True:
                b = src[si]; si += 1; ll += b
                if b != 255: break
        dst[di:di+ll] = src[si:si+ll]; si += ll; di += ll
        if si >= n: break
        off = src[si] | (src[si+1] << 8); si += 2
        ml = tok & 15
        if ml == 15:
            while True:
                b = src[si]; si += 1; ml += b
                if b != 255: break
        ml += 4; st = di - off
        if off >= ml: dst[di:di+ml] = dst[st:st+ml]
        else:
            for k in range(ml): dst[di+k] = dst[st+k]
        di += ml
    return bytes(dst[:di])
def read_block(path, index):
    f = open(path, 'rb'); head = f.read(400000); pos = head.find(b'\xd3BLK')
    for i in range(index + 1):
        f.seek(pos); m = f.read(6); hs = struct.unpack('>H', m[4:6])[0]; h = f.read(hs)
        flags, comp, alloc, used, dsize = struct.unpack('>I4sQQQ', h[:32])
        if i == index: break
        pos += 6 + hs + alloc
    raw = f.read(used)
    if comp.rstrip(b'\0') != b'lz4': return raw
    out = []; p = 0
    while p < len(raw):
        clen = struct.unpack('>I', raw[p:p+4])[0]; p += 4
        chunk = raw[p:p+clen]; p += clen
        usize = struct.unpack('<I', chunk[:4])[0]
        out.append(lz4_block(chunk[4:], usize))
    return b''.join(out)
