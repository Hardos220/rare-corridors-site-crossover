import ctypes, sys
try:
    cu = ctypes.CDLL("libcuda.so.1")
except OSError as e:
    print(f"libcuda.so.1: {e}"); sys.exit(2)
def fail(rc):
    p = ctypes.c_char_p(); cu.cuGetErrorString(rc, ctypes.byref(p))
    print(f"CUDA error {rc}: {(p.value or b'?').decode()}"); sys.exit(1)
rc = cu.cuInit(0)
if rc: fail(rc)
dev = ctypes.c_int()
rc = cu.cuDeviceGet(ctypes.byref(dev), 0)
if rc: fail(rc)
ctx = ctypes.c_void_p()
rc = cu.cuCtxCreate_v2(ctypes.byref(ctx), 0, dev)  # the MPS client connects to the server here
if rc: fail(rc)
cu.cuCtxDestroy_v2(ctx)
