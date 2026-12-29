import os
import re
import shutil
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

import providentia as prv

from .aux_functions import GENERATE_OUTPUT

# Providentia instance, network type and files that the interpolation has to write (one per
# model, species and month)
possibilities = [
    (
        prv.Providentia("tests/tests_interpolation_ghost.conf", tests=True),
        "ghost",
        [
            f"1.5/cams61_monarch_ph2-eu-000/hourly/{speci}/EBAS/{speci}_{yearmonth}.nc"
            for speci in ["sconcno2", "sconco3"]
            for yearmonth in ["201801", "201802", "201803"]
        ],
    ),
    (
        prv.Providentia("tests/tests_interpolation_nonghost.conf", tests=True),
        "nonghost",
        ["1.5/a59g-regional-000/hourly/sconco3/eea-eionet/sconco3_202301.nc"],
    ),
]


@pytest.mark.parametrize("inst, network_type, expected_files", possibilities)
def test_interpolation(inst, network_type, expected_files, capsys):
    # empty the folder, so that files of an earlier run cannot make the test pass
    generated_path = Path(f"tests/artifacts/interpolation/{network_type}")
    shutil.rmtree(generated_path, ignore_errors=True)
    generated_path.mkdir(parents=True)

    inst.interpolate(mod_root=str(generated_path))

    # add the log of each task that failed, whose path is in the output, to show the cause
    output = capsys.readouterr().out
    for task_log in re.findall(r"'([^']+\.out)'", output):
        if os.path.exists(task_log):
            output += f"\n{task_log}:\n{Path(task_log).read_text()}"
    assert "INTERPOLATION TASKS COMPLETED SUCCESSFULLY" in output, output

    # check that the files of every model, species and month were found and interpolated
    generated_files = sorted(
        str(path.relative_to(generated_path)) for path in generated_path.rglob("*.nc")
    )
    assert generated_files == sorted(expected_files)

    # regenerate the reference with GENERATE_OUTPUT
    reference_path = Path(f"tests/reference/interpolation/{network_type}")
    if GENERATE_OUTPUT:
        shutil.copytree(generated_path, reference_path, dirs_exist_ok=True)

    for file in expected_files:
        with (
            xr.open_dataset(generated_path / file, decode_times=False) as generated,
            xr.open_dataset(reference_path / file, decode_times=False) as expected,
        ):
            assert set(generated.variables) == set(expected.variables), file

            for variable in expected.variables:
                message = f"{variable} in {file}"
                generated_values = generated[variable].values
                expected_values = expected[variable].values
                assert generated[variable].dims == expected[variable].dims, message
                assert generated[variable].attrs.get("units") == expected[
                    variable
                ].attrs.get("units"), message

                # same tolerances as np.allclose for numbers, exact for text (the stations)
                if np.issubdtype(expected_values.dtype, np.number):
                    np.testing.assert_allclose(
                        generated_values,
                        expected_values,
                        rtol=1e-05,
                        atol=1e-08,
                        equal_nan=True,
                        err_msg=message,
                    )
                else:
                    np.testing.assert_array_equal(
                        generated_values, expected_values, err_msg=message
                    )
