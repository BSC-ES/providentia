from .aux_functions import read_data
import providentia as prv
import pytest


valid_sections = [
    ("expID"),
    ("expID-domain"),
    ("expID-ensembleNum"),
    ("expID-forecast"),
    ("expID-domain-ensembleNum"),
    ("expID-domain-forecast"),
    ("expID-ensembleNum-forecast"),
    ("expID_domain"),
    ("expID_domain-ensembleNum"),
    ("expID_domain-forecast"),
    ("expID_domain-ensembleNum-forecast"),
    ("expID_ensembleNum"),
    ("expID_ensembleNum-domain"),
    ("expID_ensembleNum-forecast"),
    ("expID_ensembleNum-domain-forecast"),
    ("expID_domain_Num"),
    ("expID_domain_ensembleNum_forecast"),
    ("expID-expID"),
    ("expID-expID-domain"),
    ("expID-expID-ensembleNum"),
    ("expID-expID-forecast"),
    ("expID-expID-domain-ensembleNum"),
    ("expID-expID-domain-forecast"),
    ("expID-expID-domain-ensembleNum-forecast"),
    ("expID_domain-expID_domain"),
    ("expID_domain-expID_domain-ensembleNum"),
    ("expID_domain-expID_domain-forecast"),
    ("expID_domain-expID_domain-ensembleNum-forecast"),
    ("expID_domain_ensembleNum-expID_domain_ensembleNum"),
    ("expID_domain_ensembleNum_forecast-expID_domain_ensembleNum_forecast"),
    ("expID_domain_ensembleNum"),
    ("expID_ensembleNum_domain"),
]

@pytest.mark.parametrize("section", valid_sections)
def test_valid_config(section):
    path = f"tests/reference/conf/valid/{section}/data.npy"
    inst = prv.Providentia("tests/tests_conf_options_valid.conf", section=section)
    inst.load()
    read_data(inst, path)


def test_species_accept_ghost_keys_and_species_names():
    # keys are matched keeping their case (CO is carbon monoxide, Co is cobalt)
    inst = prv.Providentia(
        network="EBAS", species="NO2, sconco3, CO, Co",
        start_date="20180101", end_date="20180201", resolution="hourly",
    )
    assert inst.species == ["sconcno2", "sconco3", "sconcco", "sconccobalt"]


def test_ghost_key_of_a_species_comes_from_the_reference_with_other_ghost_versions():
    inst = prv.Providentia(
        network="AERONET_v3_lev1.5", species="AOD_550nm", ghost_version="1.5",
        start_date="20180101", end_date="20180201", resolution="hourly",
    )
    assert inst.species == ["od550aero"]
    assert inst.parameter_dictionary["od550aero"]["ghost_key"] == "AOD_550nm"


def test_filter_species_accept_ghost_keys_with_and_without_network():
    inst = prv.Providentia(
        network="EBAS", species="O3", filter_species="EBAS:NO2(0,30), O3(0,100)",
        start_date="20180101", end_date="20180201", resolution="hourly",
    )
    assert list(inst.filter_species) == ["EBAS|sconcno2", "EBAS|sconco3"]


def test_satellite_columns_are_in_the_reference_with_their_ghost_2_0_key():
    # settings/satellites.yaml: NO2 as nitrogen dioxide tropospheric column (data_type), its long name in the GHOST 2.0 parameters;
    # NO2 still means the in situ species
    inst = prv.Providentia(
        network="EBAS", species="NO2",
        start_date="20180101", end_date="20180201", resolution="hourly",
    )
    assert inst.species == ["sconcno2"]
    assert inst.parameter_dictionary["colno2trop"]["ghost_key"] == "NO2_TROPCOL"
    assert inst.parameter_dictionary["colno2trop"]["matrix"] == "column-gas"
