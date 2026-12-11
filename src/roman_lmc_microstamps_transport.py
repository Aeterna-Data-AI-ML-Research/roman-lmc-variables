"""Read only the ASDF LZ4 chunks intersecting requested Roman stamp rows."""
import io
import re
import struct

import lz4.block
import numpy as np
import yaml

HEADER = struct.Struct('>4sHI4sQQQ16s')
BLOCK_MAGIC = b'\xd3BLK'
LAYER_NAMES = ('data','err','dq')


def asdf_layout(prefix,reader,extent):
    schema = yaml.load(prefix,Loader=yaml.BaseLoader)['roman']
    tail_start = extent-min(extent,16384)
    tail = reader(tail_start,extent-tail_start)
    marker = b'#ASDF BLOCK INDEX\n'
    if marker not in tail:
        raise ValueError('Missing ASDF block index in object tail')
    index = tuple(map(int,re.findall(rb'^- (\d+)\s*$',tail.rsplit(marker,1)[1],re.M)))
    if not index or list(index)!=sorted(set(index)) or not all(len(prefix)<=i<extent for i in index):
        raise ValueError('Invalid ASDF block index')
    layers = {}
    for name in LAYER_NAMES:
        spec = schema[name]
        dims = tuple(map(int,spec['shape']))
        if dims!=(4088,4088) or spec.get('offset','0')!='0' or 'strides' in spec:
            raise ValueError(f'Unexpected layout for {name}')
        dtype = np.dtype(spec['datatype']).newbyteorder({'little':'<','big':'>'}[spec['byteorder']])
        i = int(spec['source'])
        if not 0<=i<len(index):
            raise ValueError(f'Invalid block index for {name}')
        kind,hlen,flags,compression,allocated,stored,raw,checksum = HEADER.unpack(reader(index[i],HEADER.size))
        start = index[i]+6+hlen
        if kind!=BLOCK_MAGIC or flags!=0 or hlen<48 or raw!=np.prod(dims)*dtype.itemsize or stored>allocated:
            raise ValueError(f'Invalid block for {name}')
        if start+allocated>(index[i+1] if i+1<len(index) else extent):
            raise ValueError(f'Physical block extent failed for {name}')
        if compression not in (b'lz4\x00',b'\x00'*4):
            raise ValueError(f'Unexpected ASDF compression codec for {name}')
        layers[name] = (dtype,dims,start,stored,raw,compression)
    return layers


def row_groups(bounds,height):
    mask = np.zeros(height,dtype=bool)
    for _,y0,_,y1 in bounds:
        mask[y0:y1] = True
    ix = np.r_[0,np.flatnonzero(np.diff(mask))+1,len(mask)]
    return [(int(a),int(b)) for a,b in zip(ix,ix[1:]) if mask[a]]


def chunks_to_rows(reader, spec, groups, *, read_ahead=0):
    dtype,(height,width),base,stored,raw,codec = spec
    stride = width*dtype.itemsize
    wanted = [(a*stride,b*stride) for a,b in groups]
    output = [bytearray(b-a) for a,b in wanted]
    if codec==b'\x00'*4:
        for bucket,(a,b) in zip(output,wanted,strict=True):
            bucket[:] = reader(base+a,b-a)
    else:
        if stored<=4*1024**2:
            full_block = reader(base,stored)
            block = io.BytesIO(full_block)
            def take(offset,n):
                block.seek(offset-base)
                return block.read(n)
        elif read_ahead:
            cache_start,cache = base,b''

            def take(offset,n):
                nonlocal cache_start,cache
                end = cache_start+len(cache)
                if cache_start<=offset and offset+n<=end:
                    return cache[offset-cache_start:offset-cache_start+n]
                if n<=8:
                    return reader(offset,n)
                prefix = cache[offset-cache_start:] if cache_start<=offset<end else b''
                start = offset+len(prefix)
                length = min(base+stored-start,max(n-len(prefix),read_ahead))
                cache_start,cache = offset,prefix+reader(start,length)
                return cache[:n]
        else:
            take = reader
        offset,cursor = base,0
        next_header = None
        while offset<base+stored and cursor<raw:
            length_header = next_header if next_header is not None else take(offset,8)
            next_header = None
            packed = int.from_bytes(length_header[:4],'big')
            size = int.from_bytes(length_header[4:],'little')
            if packed<5 or size<=0 or cursor+size>raw or offset+4+packed>base+stored:
                raise ValueError('Invalid ASDF LZ4 chunk extent')
            end = cursor+size
            hits = [i for i,(a,b) in enumerate(wanted) if a<end and b>cursor]
            if hits:
                preview = 8 if offset+4+packed+8<=base+stored else 0
                block_payload = take(offset+4,packed+preview)
                if preview:
                    next_header = block_payload[-preview:]
                unpacked = lz4.block.decompress(block_payload[:packed])
                if len(unpacked)!=size:
                    raise ValueError('Decompressed LZ4 chunk length mismatch')
                for i in hits:
                    a,b = wanted[i]
                    left,right = max(a,cursor),min(b,end)
                    output[i][left-a:right-a] = unpacked[left-cursor:right-cursor]
            cursor,offset = end,offset+4+packed
            if cursor>=wanted[-1][1]:
                break
        if cursor<wanted[-1][1]:
            raise ValueError('ASDF chunks do not cover the requested science rows')
    return [np.frombuffer(raw,dtype=dtype).reshape((b-a,width))
            for raw,(a,b) in zip(output,groups,strict=True)]


def read_stamps(prefix,reader,extent,bounds,*,read_ahead=0):
    layout = asdf_layout(prefix,reader,extent)
    groups = row_groups(bounds,4088)
    if not groups:
        raise ValueError('No stamp rows requested')
    result = {}
    for name in LAYER_NAMES:
        rows = chunks_to_rows(reader,layout[name],groups,read_ahead=read_ahead)
        result[name] = np.stack([next(rows[i][y0-a:y1-a,x0:x1] for i,(a,b) in enumerate(groups) if a<=y0<y1<=b)
                                 for x0,y0,x1,y1 in bounds])
    return result
