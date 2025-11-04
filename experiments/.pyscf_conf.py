from pyscf import __config__
import psutil
MAX_MEMORY = int(psutil.virtual_memory().available / 1e6) * 0.75

# MAX_MEMORY = getattr(__config__, 'MAX_MEMORY')