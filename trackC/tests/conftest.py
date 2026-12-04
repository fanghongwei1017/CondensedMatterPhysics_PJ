import os
import sys

# make `import tc` work no matter where pytest is started from
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
