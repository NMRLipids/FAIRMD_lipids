"""
Test module for ranking table creation.

Test data is stored in `./ToyData/Simulations.2`

-------------------------------------------------------------------------------
NOTE: globally import of fairmd-lipids is **STRICTLY FORBIDDEN** because it
      breaks the substitution of global path folders
"""

import os
import shutil
import pytest
import pytest_check as check

# run only on sim2 mocking data
pytestmark = [pytest.mark.sim2, pytest.mark.min]


def test_make_ranking():
    """Test the make_ranking function."""
    from fairmd.lipids.bin.make_ranking import make_ranking
    from fairmd.lipids import FMDL_DATA_PATH

    rnkpath = os.path.join(FMDL_DATA_PATH, "Ranking")
    try:
        os.makedirs(rnkpath)

        make_ranking()

        check.is_true(os.path.isfile(os.path.join(rnkpath, "FF_ranking.csv")), "FF_ranking.csv not created")
        check.is_true(os.path.isfile(os.path.join(rnkpath, "OP_ranking.csv")), "OP_ranking.csv not created")
        check.is_true(os.path.isfile(os.path.join(rnkpath, "POPC_ranking.csv")), "OP_ranking.csv not created")
    finally:
        shutil.rmtree(rnkpath)


@pytest.mark.parametrize("column", ["Q_FF", "Q_OP"])
def test_equal_scores_are_ordered_by_id(column):
    """Rows with equal scores keep one order, whatever order the systems were loaded in."""
    import pandas as pd

    from fairmd.lipids.bin.make_ranking import _sort_by_quality

    # long enough for the default quicksort to reorder ties
    df = pd.DataFrame({"ID": range(100), column: [0.5, 0.7] * 50})
    expected = [*range(1, 100, 2), *range(0, 100, 2)]

    check.equal(_sort_by_quality(df, column)["ID"].tolist(), expected)
    shuffled = df.sample(frac=1, random_state=1)
    check.equal(_sort_by_quality(shuffled, column)["ID"].tolist(), expected)
