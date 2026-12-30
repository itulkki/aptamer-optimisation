from time import perf_counter
from typing import Dict, List, Optional, Tuple
import math

class Profiler:
    def __init__(self, name: str):
        self._name = name
        self._modes: Dict[str, List[float]] = dict()
        self._mode: Optional[str] = None
        self._start_time: float = -1.0

    def __del__(self):
        print(f'\n==============================\n{self._name}')
        if self._mode is not None or self._start_time != -1.0:
            print(f'incorrect state: mode: {self._mode}, start time: {self._start_time}, current time: {perf_counter()}')
        for mode, measurements in self._modes.items():
            min_v, max_v, mean_v, total_v = self._get_statistics(measurements)
            print(f'  {mode}:\n    count: {len(measurements)}, min: {min_v}, max: {max_v}, mean: {mean_v}, total: {total_v}')
        print(f'==============================\n')

    def _get_statistics(self, measurements: List[float]) -> Tuple[float, float, float, float]:
        min_v = math.inf
        max_v = -math.inf
        total = 0.0
        for value in measurements:
            total += value
            if value < min_v:
                min_v = value
            if value > max_v:
                max_v = value
        return min_v, max_v, total / len(measurements), total

    def start(self, mode: str):
        assert(self._mode is None and self._start_time == -1.0)
        self._mode = mode
        if mode not in self._modes:
            self._modes[mode] = []
        self._start_time = perf_counter()

    def stop(self):
        stop_time = perf_counter()
        assert(self._start_time > 0.0 and self._mode is not None)
        elapsed = stop_time - self._start_time
        self._modes[self._mode].append(elapsed)
        self._mode = None
        self._start_time = -1.0
        return elapsed
