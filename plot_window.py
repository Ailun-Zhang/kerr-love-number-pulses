from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'pulse/scripts'))
if '--computed' not in sys.argv:sys.argv.append('--snapshots')
from draw import plotwindow
plotwindow()
