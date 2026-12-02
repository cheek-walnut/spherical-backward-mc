import subprocess
import sys
from pathlib import Path

import pytest


def test_draw_archived_figures(tmp_path):
    pytest.importorskip('matplotlib')
    script = Path(__file__).resolve().parents[1] / 'bin' / 'figures.py'
    subprocess.run([sys.executable, '-B', str(script), '--out', str(tmp_path)], check=True)
    assert len(list(tmp_path.glob('*.png'))) == 4
