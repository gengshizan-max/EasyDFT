import pytest

from easydft.task_router import (
    TASK_REGISTRY,
    get_task,
    headline_tasks,
    list_tasks,
    other_tasks,
)


def test_stage1_tasks_registered():
    for task_id in ("opt", "sp", "freq", "opt_freq"):
        assert task_id in TASK_REGISTRY


def test_get_task_returns_spec():
    spec = get_task("opt_freq")
    assert spec.task_id == "opt_freq"
    assert spec.default_params["functional"] == "B3LYP"
    assert spec.default_params["basis"] == "def2-SVP"
    assert spec.default_params["charge"] == 0
    assert spec.default_params["mult"] == 1


def test_unknown_task_raises():
    with pytest.raises(ValueError, match="Unknown task"):
        get_task("non_existent_task")


def test_headline_and_other_partition():
    h = {t.task_id for t in headline_tasks()}
    o = {t.task_id for t in other_tasks()}
    assert h.isdisjoint(o)
    assert h | o == set(t.task_id for t in list_tasks())
    assert h, "at least one headline task expected"
