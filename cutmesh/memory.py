"""Resident memory of the process, for the peak per stage of a run (mesher.Timer).

peak_bytes(): the largest resident memory of the process so far (Linux VmHWM, macOS and
other Unix ru_maxrss, Windows PeakWorkingSetSize), None where it cannot be read.
current_bytes(): the resident memory now (Linux /proc/self/statm, Windows WorkingSetSize),
None where it cannot be read (macOS).
Sampler: a thread that reads current_bytes() every interval seconds and keeps the largest
value since the last reset(); the peak of a stage is the process peak where the stage
raised it (exact), else the largest sample (memory held for less than an interval can be
missed).  Nothing here changes what the kernel counts (ru_maxrss stays the peak of the
whole process)."""
import os
import sys
import threading


def _win_counters():
    import ctypes
    from ctypes import wintypes

    class PMC(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                    ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]
    c = PMC(); c.cb = ctypes.sizeof(PMC)
    k32, psapi = ctypes.WinDLL("kernel32"), ctypes.WinDLL("psapi")
    k32.GetCurrentProcess.restype = wintypes.HANDLE       # 64-bit handle: the default int truncates it
    psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]
    if not psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(c), c.cb):
        return None
    return c


def _status_kb(field):
    with open("/proc/self/status") as f:
        for line in f:
            if line.startswith(field + ":"):
                return int(line.split()[1])
    return None


def peak_bytes():
    """the largest resident memory of the process so far, in bytes (None: unknown)"""
    try:
        if sys.platform.startswith("linux"):
            kb = _status_kb("VmHWM")
            if kb is not None:
                return kb * 1024
        if sys.platform == "win32":
            c = _win_counters()
            return None if c is None else int(c.PeakWorkingSetSize)
        import resource
        r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return int(r) if sys.platform == "darwin" else int(r) * 1024      # macOS: bytes, else kB
    except Exception:
        return None


_PAGE = None


def current_bytes():
    """the resident memory of the process now, in bytes (None: unknown)"""
    global _PAGE
    try:
        if sys.platform.startswith("linux"):
            if _PAGE is None:
                _PAGE = os.sysconf("SC_PAGE_SIZE")
            with open("/proc/self/statm") as f:
                return int(f.read().split()[1]) * _PAGE
        if sys.platform == "win32":
            c = _win_counters()
            return None if c is None else int(c.WorkingSetSize)
    except Exception:
        pass
    return None


class Sampler:
    """the largest current_bytes() since reset(), sampled every interval seconds by a daemon
    thread (none where the current memory cannot be read); stop() ends the thread"""

    def __init__(self, interval=0.05):
        self.interval = interval
        self._box = [current_bytes()]
        self._stop = threading.Event()
        self._thread = None
        if self._box[0] is not None:
            self._thread = threading.Thread(target=self._run, args=(self._box, self._stop, interval),
                                            name="cutmesh-memory", daemon=True)
            self._thread.start()

    @staticmethod
    def _run(box, stop, interval):
        # (the box and the event only: the thread does not keep the Sampler alive)
        while not stop.wait(interval):
            v = current_bytes()
            if v is not None and (box[0] is None or v > box[0]):
                box[0] = v

    def reset(self):
        """start a new maximum from the memory now; returns the maximum before"""
        m = self._box[0]
        self._box[0] = current_bytes()
        return m

    def maximum(self):
        """the largest sample since reset(), with the memory now (None: unknown)"""
        v = current_bytes()
        m = self._box[0]
        if v is None:
            return m
        return v if m is None else max(m, v)

    def stop(self):
        self._stop.set()

    def __del__(self):
        self._stop.set()
