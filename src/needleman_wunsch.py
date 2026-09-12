import ctypes
from typing import List

class Result(ctypes.Structure):
    _fields_ = [
        ('coords', ctypes.POINTER(ctypes.c_int)),
        ('coord_count', ctypes.c_int),
        ('score', ctypes.c_float)
    ]

lib = ctypes.CDLL('./needleman_wunsch_lib.so')

lib.needleman_wunsch.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.POINTER(Result)]
lib.needleman_wunsch.restype = ctypes.c_int

lib.free_result.argtypes = [ctypes.POINTER(Result)]
lib.free_result.restype = None

def align(a: str, b: str):
    result = Result()
    code = lib.needleman_wunsch(a.encode('ascii'), b.encode('ascii'), ctypes.byref(result))
    if code != 0:
        raise RuntimeError('failure in alignment C function')
    max_steps = len(a) + len(b) + 2
    row_coords: List[int] = []
    col_coords: List[int] = []
    for i in range(result.coord_count):
        row_coords.append(result.coords[i])
        col_coords.append(result.coords[max_steps + i])
        i += 1
    score: float = result.score
    lib.free_result(ctypes.byref(result))
    return score, [row_coords, col_coords]
