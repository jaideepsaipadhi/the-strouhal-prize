"""pytest isolation (REVIEW2): reset module-level solver state between test modules so results do not depend
on test order (gal_core Core cache / phase refs / Re, gal_bc frozen DtN anchor)."""
import os, sys
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


@pytest.fixture(autouse=True, scope="module")
def _reset_gal_state():
    def reset():
        try:
            import gal_core
            gal_core.set_re(float(os.environ.get("GAL_RE", "65")))
            gal_core.reset_state()
        except Exception:
            pass
        try:
            import gal_bc
            gal_bc.set_dtn_anchor(None)
        except Exception:
            pass
    reset()
    yield
    reset()
