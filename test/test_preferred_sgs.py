import tempfile
from pathlib import Path

import pytest

from cpg_utils import config

# utils reads workflow.gatk_sv_commit on import, so give it a minimal config first
_CONFIG = Path(tempfile.mkdtemp()) / 'config.toml'
_CONFIG.write_text("[workflow]\ngatk_sv_commit = 'test'\n")
config.set_config_paths([str(_CONFIG)])

from cpg_flow_gatk_sv.utils import select_preferred_sgs  # noqa: E402


def test_unique_participants_pass_through_unchanged():
    mapping = {'SG1': 'P1', 'SG2': 'P2'}
    assert select_preferred_sgs(mapping, preferred_sgs=[], dataset_name='ds') == mapping


def test_keeps_preferred_sg_and_drops_the_others():
    mapping = {'SG1': 'P1', 'SG2': 'P1', 'SG3': 'P2', 'SG4': 'P2', 'SG5': 'P3'}
    result = select_preferred_sgs(mapping, preferred_sgs=['SG2', 'SG3'], dataset_name='ds')
    assert result == {'SG2': 'P1', 'SG3': 'P2', 'SG5': 'P3'}


def test_does_not_modify_input():
    mapping = {'SG1': 'P1', 'SG2': 'P1'}
    select_preferred_sgs(mapping, preferred_sgs=['SG2'], dataset_name='ds')
    assert mapping == {'SG1': 'P1', 'SG2': 'P1'}


def test_preferred_sgs_for_unique_participants_or_other_datasets_are_ignored():
    mapping = {'SG1': 'P1', 'SG2': 'P1', 'SG3': 'P3'}
    result = select_preferred_sgs(mapping, preferred_sgs=['SG1', 'SG3', 'SG999'], dataset_name='ds')
    assert result == {'SG1': 'P1', 'SG3': 'P3'}


def test_fails_when_shared_participant_has_no_preferred_sg():
    mapping = {'SG1': 'P1', 'SG2': 'P1', 'SG3': 'P2', 'SG4': 'P2'}
    with pytest.raises(ValueError, match=r'P2 \(SG3, SG4: none are preferred\)'):
        select_preferred_sgs(mapping, preferred_sgs=['SG1'], dataset_name='ds')


def test_fails_when_preferred_sg_is_not_in_the_mapping():
    # e.g. the preferred SG is inactive, or not in the input cohorts
    mapping = {'SG1': 'P1', 'SG2': 'P1'}
    with pytest.raises(ValueError, match='none are preferred'):
        select_preferred_sgs(mapping, preferred_sgs=['SG3'], dataset_name='ds')


def test_fails_when_shared_participant_has_several_preferred_sgs():
    mapping = {'SG1': 'P1', 'SG2': 'P1', 'SG3': 'P1'}
    with pytest.raises(ValueError, match='several are preferred'):
        select_preferred_sgs(mapping, preferred_sgs=['SG1', 'SG2'], dataset_name='ds')
