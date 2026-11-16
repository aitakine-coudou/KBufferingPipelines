from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import struct
from typing import Iterator, Optional, Any
import numpy as np

NUMTYPE = {
    1: np.complex64,
    2: np.float32,
    3: np.complex64,
    4: np.float64,
    5: np.complex128,
    8: np.int8,
    16: np.int16,
    32: np.int32,
    64 + 8: np.uint8,
    64 + 16: np.uint16,
    64 + 32: np.uint32,
}
ORDER_NUMTYPE = {
    1: 'c8',
    2: 'f4',
    3: 'c8',
    4: 'f8',
    5: 'c16',
    8: 'i1',
    16: 'i2',
    32: 'i4',
    64 + 8: 'u1',
    64 + 16: 'u2',
    64 + 32: 'u4',
}


def _cstr(data: bytes, start: int, end: int) -> bytes:
    stop = data.find(b'\x00', start, end)
    if stop < 0:
        stop = end
    return data[start:stop]


def _decode(data: bytes) -> str:
    return data.decode('utf-8', errors='replace')


@dataclass
class IgorWave:
    name: str
    data: Any
    data_units: str
    axis_units: tuple[str, str, str, str]
    axis_start: tuple[float, float, float, float]
    axis_delta: tuple[float, float, float, float]
    dims: tuple[int, int, int, int]
    notes: bytes
    formula: bytes
    version: int
    folder_path: tuple[str, ...]

    def x_values(self, dim: int = 0) -> np.ndarray:
        n = self.dims[dim]
        return self.axis_start[dim] + self.axis_delta[dim] * np.arange(n, dtype=float)

    @property
    def full_path(self) -> str:
        return ':'.join((*self.folder_path, self.name))


def parse_wave_record(data: bytes, order: str, folder_path: tuple[str, ...] = ('root',)) -> IgorWave:
    version, = struct.unpack_from(order + 'h', data, 0)
    textindsize = 0
    Esize = [0] * 9
    if version == 1:
        pos = 8
        extra_offset, checksum = struct.unpack_from(order + 'ih', data, 2)
        formula_size = note_size = pic_size = 0
    elif version == 2:
        pos = 16
        extra_offset, note_size, pic_size, checksum = struct.unpack_from(order + 'iiih', data, 2)
        formula_size = 0
    elif version == 3:
        pos = 20
        extra_offset, note_size, formula_size, pic_size, checksum = struct.unpack_from(order + 'iiiih', data, 2)
    elif version == 5:
        checksum, extra_offset, formula_size, note_size = struct.unpack_from(order + 'hiii', data, 2)
        Esize = list(struct.unpack_from(order + 'iiiiiiiii', data, 16))
        textindsize, = struct.unpack_from(order + 'i', data, 52)
        pic_size = 0
        pos = 64
    else:
        raise ValueError(f'unknown wave version {version}')

    extra_offset += pos
    if version in (1, 2, 3):
        num_type, = struct.unpack_from(order + 'h', data, pos)
        name_b = _cstr(data, pos + 6, pos + 26)
        data_units_b = _cstr(data, pos + 34, pos + 38)
        xaxis_b = _cstr(data, pos + 38, pos + 42)
        points, = struct.unpack_from(order + 'i', data, pos + 42)
        hsA, hsB = struct.unpack_from(order + 'dd', data, pos + 48)
        dims = (points, 0, 0, 0)
        axis_delta = (hsA, 0.0, 0.0, 0.0)
        axis_start = (hsB, 0.0, 0.0, 0.0)
        axis_units_b = (xaxis_b, b'', b'', b'')
        pos += 110
    else:
        created, modified, points, num_type = struct.unpack_from(order + 'IIih', data, pos + 4)
        name_b = _cstr(data, pos + 28, pos + 60)
        dims = tuple(struct.unpack_from(order + 'iiii', data, pos + 68))
        sf = struct.unpack_from(order + 'dddddddd', data, pos + 84)
        axis_delta = tuple(float(x) for x in sf[:4])
        axis_start = tuple(float(x) for x in sf[4:])
        data_units_b = _cstr(data, pos + 148, pos + 152)
        axis_units_b = tuple(_cstr(data, pos + 152 + 4 * i, pos + 156 + 4 * i) for i in range(4))
        pos += 320

    if num_type == 0:
        text = data[pos:extra_offset]
        if textindsize:
            textind = np.frombuffer(data[-textindsize:], dtype=np.dtype(order + 'i4')).astype(int)
            textind = np.hstack(([0], textind))
            value = [text[textind[i]:textind[i + 1]] for i in range(len(textind) - 1)]
        else:
            value = text
    else:
        if num_type not in ORDER_NUMTYPE:
            raise ValueError(f'unsupported wave numeric type {num_type}')
        trimdims = tuple(int(d) for d in dims if d)
        dtype = np.dtype(order + ORDER_NUMTYPE[num_type])
        count = int(np.prod(trimdims))
        nbytes = dtype.itemsize * count
        value = np.frombuffer(data, dtype=dtype, count=count, offset=pos).copy()
        if trimdims:
            value = value.reshape(trimdims, order='F' if len(trimdims) > 1 else 'C')

    pos = extra_offset
    formula = data[pos:pos + formula_size]
    pos += formula_size
    notes = data[pos:pos + note_size]
    pos += note_size

    data_units = data_units_b
    axis_units = list(axis_units_b)
    if version == 5:
        offsets = np.cumsum(np.hstack(([pos], Esize))).astype(int)
        Edata_units = data[offsets[0]:offsets[1]]
        Eaxis_units = [data[offsets[i]:offsets[i + 1]] for i in range(1, 5)]
        if Edata_units:
            data_units = Edata_units
        for i, u in enumerate(Eaxis_units):
            if u:
                axis_units[i] = u

    return IgorWave(
        name=_decode(name_b),
        data=value,
        data_units=_decode(data_units).rstrip('\x00'),
        axis_units=tuple(_decode(x).rstrip('\x00') for x in axis_units),
        axis_start=axis_start,
        axis_delta=axis_delta,
        dims=tuple(int(x) for x in dims),
        notes=notes,
        formula=formula,
        version=int(version),
        folder_path=folder_path,
    )


def iter_pxp(path: str | Path, include_unknown: bool = False) -> Iterator[dict[str, Any]]:
    """Iterate Igor packed-experiment records using one byte order per file.

    The original local reader inferred byte order independently for every
    record, which mis-read record headers whose low byte happened to be zero.
    Igor PXP files use one byte order for the entire packed file.  The supplied
    Kabeer files are little-endian; the first record is used to confirm this and
    that order is retained for all subsequent records.
    """
    path = Path(path)
    folder_stack = ['root']
    with path.open('rb') as f:
        order: str | None = None
        while True:
            header = f.read(8)
            if not header:
                break
            if len(header) != 8:
                raise IOError('truncated PXP record header')
            if order is None:
                # Try little endian first (all supplied files), then big endian.
                candidates = []
                for candidate in ('<', '>'):
                    rt, ver, length = struct.unpack(candidate + 'Hhi', header)
                    base_rt = rt & 0x7FFF
                    if 0 <= length <= path.stat().st_size and base_rt in {0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20}:
                        candidates.append(candidate)
                order = candidates[0] if candidates else '<'
            record_type_raw, version, length = struct.unpack(order + 'Hhi', header)
            superseded = bool(record_type_raw & 0x8000)
            record_type = record_type_raw & 0x7FFF
            if length < 0:
                raise IOError(f'negative PXP record length {length}')
            data = f.read(length)
            if len(data) != length:
                raise IOError('truncated PXP record')
            if superseded:
                continue
            if record_type == 9:
                name = _decode(data.split(b'\x00', 1)[0])
                folder_stack.append(name)
                yield {'type': 'folder_start', 'name': name, 'folder_path': tuple(folder_stack)}
            elif record_type == 10:
                yield {'type': 'folder_end', 'folder_path': tuple(folder_stack)}
                if len(folder_stack) > 1:
                    folder_stack.pop()
            elif record_type == 3:
                try:
                    wave = parse_wave_record(data, order, tuple(folder_stack))
                    yield {'type': 'wave', 'wave': wave, 'folder_path': tuple(folder_stack)}
                except Exception as exc:
                    yield {'type': 'wave_error', 'error': repr(exc), 'folder_path': tuple(folder_stack), 'length': length}
            elif record_type == 2:
                yield {'type': 'history', 'data': data, 'folder_path': tuple(folder_stack)}
            elif record_type == 4:
                yield {'type': 'recreation', 'data': data, 'folder_path': tuple(folder_stack)}
            elif record_type == 5:
                yield {'type': 'procedure', 'data': data, 'folder_path': tuple(folder_stack)}
            elif include_unknown:
                yield {'type': 'unknown', 'record_type': record_type, 'version': version, 'length': length, 'folder_path': tuple(folder_stack)}


def load_waves(path: str | Path, name_contains: Optional[str] = None) -> dict[str, IgorWave]:
    out: dict[str, IgorWave] = {}
    for rec in iter_pxp(path):
        if rec['type'] != 'wave':
            continue
        wave: IgorWave = rec['wave']
        if name_contains is None or name_contains.lower() in wave.name.lower():
            out[wave.full_path] = wave
    return out


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('pxp')
    parser.add_argument('--contains', default=None)
    args = parser.parse_args()
    n = 0
    for rec in iter_pxp(args.pxp):
        if rec['type'] == 'wave':
            w = rec['wave']
            if args.contains and args.contains.lower() not in w.name.lower():
                continue
            print(w.full_path, w.data.shape if hasattr(w.data, 'shape') else type(w.data), w.data_units, w.axis_delta, w.axis_start)
            n += 1
        elif rec['type'] == 'wave_error':
            print('WAVE_ERROR', rec)
    print('waves', n)
