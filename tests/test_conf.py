from .aux_functions import read_data
import providentia as prv
import pytest


# section of the conf and its reference: sections that select the same data have the same one
valid_sections = [
    ("expID", "one_model"),
    ("expID-domain", "one_model"),
    ("expID-ensembleNum", "one_model"),
    ("expID-forecast", "one_model_forecast"),
    ("expID-domain-ensembleNum", "one_model"),
    ("expID-domain-forecast", "one_model_forecast"),
    ("expID-ensembleNum-forecast", "one_model_forecast"),
    ("expID_domain", "one_model"),
    ("expID_domain-ensembleNum", "one_model"),
    ("expID_domain-forecast", "one_model_forecast"),
    ("expID_domain-ensembleNum-forecast", "one_model_forecast"),
    ("expID_ensembleNum", "one_model"),
    ("expID_ensembleNum-domain", "one_model"),
    ("expID_ensembleNum-forecast", "one_model_forecast"),
    ("expID_ensembleNum-domain-forecast", "one_model_forecast"),
    ("expID_domain_Num", "one_model"),
    ("expID_domain_ensembleNum_forecast", "one_model_forecast"),
    ("expID-expID", "two_models"),
    ("expID-expID-domain", "two_models"),
    ("expID-expID-ensembleNum", "two_models"),
    ("expID-expID-forecast", "two_models_forecast"),
    ("expID-expID-domain-ensembleNum", "two_models"),
    ("expID-expID-domain-forecast", "two_models_forecast"),
    ("expID-expID-domain-ensembleNum-forecast", "two_models_forecast"),
    ("expID_domain-expID_domain", "two_models"),
    ("expID_domain-expID_domain-ensembleNum", "two_models"),
    ("expID_domain-expID_domain-forecast", "two_models_forecast"),
    ("expID_domain-expID_domain-ensembleNum-forecast", "two_models_forecast"),
    ("expID_domain_ensembleNum-expID_domain_ensembleNum", "two_models"),
    ("expID_domain_ensembleNum_forecast-expID_domain_ensembleNum_forecast", "two_models_forecast"),
    ("expID_domain_ensembleNum", "one_model"),
    ("expID_ensembleNum_domain", "one_model"),
]

@pytest.mark.parametrize("section, reference", valid_sections)
def test_valid_config(section, reference):
    path = f"tests/reference/conf/{reference}.npy"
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
