import copy
import json
from pathlib import Path
import numpy as np
import pytest
from thermoscene.building_network import assemble_network, load_ep06_contract

ROOT = Path(__file__).resolve().parents[1]
CONTRACT = ROOT/'validation/energyplus/EP06_network_contract.json'


def path(id, kind, a, b, h, cells=0):
    return dict(id=id,kind=kind,zone_a=a,zone_b=b,reservoir=None if b else kind,
        storage_cells=cells,storage_mode='distributed_wall' if cells else 'resistance_only',
        storage_capacity_J_K=100*cells, H_W_K=h,area_m2=1,U_W_m2K=h,
        series_resistances_K_W=[1/(h*(cells+1))]*(cells+1))


def fixture():
    return ([dict(id='a',air_capacity_J_K=1000),dict(id='b',air_capacity_J_K=2000)],
            [path('o','outdoor','a',None,5,2),path('i','internal','a','b',3),path('g','ground','b',None,2)])


def test_analytic_network():
    z,p=fixture(); m=assemble_network(z,p)
    np.testing.assert_allclose(m.reduced_K,[[8,-3],[-3,5]])
    np.testing.assert_allclose(m.steady_loads([20,15],0,10),[115,-5])
    t=m.steady_state([20,15],0,10)
    np.testing.assert_allclose(m.K@t-m.O*0-m.G*10,[115,-5,0,0],atol=1e-10)
    assert not m.K.flags.writeable


@pytest.mark.parametrize('bad',['duplicate','negative','endpoint','count','nan','reservoir','storage','bool','disconnected'])
def test_invalid(bad):
    z,p=fixture()
    if bad=='duplicate': p.append(copy.deepcopy(p[0]))
    elif bad=='negative': p[0]['H_W_K']=-1
    elif bad=='endpoint': p[0]['zone_a']='missing'
    elif bad=='count': p[0]['series_resistances_K_W'].pop()
    elif bad=='nan': p[0]['storage_capacity_J_K']=float('nan')
    elif bad=='reservoir': p[0]['reservoir']='ground'
    elif bad=='storage': p[0]['storage_capacity_J_K']=0
    elif bad=='bool': p[0]['storage_cells']=True
    elif bad=='disconnected': p=[p[1]]
    with pytest.raises(ValueError): assemble_network(z,p)


def test_fzk_contract():
    m=load_ep06_contract(CONTRACT)
    assert (len(m.zone_ids),len(m.path_ids),len(m.C))==(7,52,349)
    np.testing.assert_allclose(m.steady_loads([20]*7,0,10).sum(),2983.512487,atol=1e-6)
    np.testing.assert_allclose(m.steady_loads([20]*7,-10,5).sum(),4475.268731,atol=1e-6)
    c=json.loads(CONTRACT.read_text(encoding='utf-8-sig'))
    for case in c['steady_cases'].values():
        t=[case['zone_temperature_C'][g] for g in m.zone_ids]
        x=m.steady_state(t,case['outdoor_C'],case['ground_reference_C'])
        q=m.K@x-m.O*case['outdoor_C']-m.G*case['ground_reference_C']
        np.testing.assert_allclose(q[7:],0,atol=1e-8)
        np.testing.assert_allclose(q[:7],m.steady_loads(t,case['outdoor_C'],case['ground_reference_C']),atol=1e-8)


def test_bad_contract_summary(tmp_path):
    c=json.loads(CONTRACT.read_text(encoding='utf-8-sig')); c['states']+=1
    p=tmp_path/'bad.json'; p.write_text(json.dumps(c))
    with pytest.raises(ValueError): load_ep06_contract(p)
