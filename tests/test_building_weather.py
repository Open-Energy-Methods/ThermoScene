import hashlib
import zipfile
import numpy as np
import pytest
from thermoscene.building_weather import CALENDAR, parse_epw, load_weather, interval_forcing


def epw(minute=60):
    header=['LOCATION,Test,Region,DEU,Synthetic,107270,49,8,1,100']+['X']*6+['DATA PERIODS,1,1,Data,Monday,1/1,12/31']
    rows=[','.join(map(str,[2001+t.month%2,t.month,t.day,t.hour+1,minute,'?',t.hour-10]+[0]*28)) for t in CALENDAR]
    return ('\n'.join(header+rows)+'\n').encode()


@pytest.mark.parametrize('minute',[0,60])
def test_calendar_and_metadata(minute):
    raw=epw(minute); w=parse_epw(raw)
    assert w.minute_convention==minute and w.record_years==(2001,2002)
    assert w.station=='107270' and w.utc_offset_hours==1
    assert w.epw_sha256==hashlib.sha256(raw).hexdigest()==w.archive_sha256
    np.testing.assert_array_equal(w.dry_bulb_C,np.tile(np.arange(24)-10,365))
    assert not w.dry_bulb_C.flags.writeable


@pytest.mark.parametrize('kind',['missing','duplicate','minute','nan','sentinel','field_count','period','location'])
def test_bad_epw(kind):
    rows=epw().decode().splitlines(); r=rows[8].split(',')
    if kind=='missing': rows.pop()
    elif kind=='duplicate': rows[9]=rows[8]
    elif kind=='minute': r[4]='0'; rows[8]=','.join(r)
    elif kind in ('nan','sentinel'): r[6]='nan' if kind=='nan' else '99.9'; rows[8]=','.join(r)
    elif kind=='field_count': rows[8]=','.join(r[:-1])
    elif kind=='period': rows[7]='DATA PERIODS,1,2'
    elif kind=='location': rows[0]=rows[0].replace(',49,',',nan,')
    with pytest.raises(ValueError): parse_epw('\n'.join(rows).encode())


def test_archive_checksums(tmp_path):
    raw=epw(); p=tmp_path/'a.zip'
    with zipfile.ZipFile(p,'w') as z: z.writestr('folder/a.epw',raw); z.writestr('notes.txt','test')
    w=load_weather(p,expected_station='107270',expected_epw_sha256=hashlib.sha256(raw).hexdigest())
    assert w.archive_sha256==hashlib.sha256(p.read_bytes()).hexdigest() and w.epw_member=='folder/a.epw'
    with pytest.raises(ValueError): load_weather(p,expected_station='bad')
    with pytest.raises(ValueError): load_weather(p,expected_epw_sha256='0'*64)
    with zipfile.ZipFile(p,'a') as z: z.writestr('b.epw',raw)
    with pytest.raises(ValueError): load_weather(p)


def test_plain_epw(tmp_path):
    p=tmp_path/'a.epw'; p.write_bytes(epw()); w=load_weather(p)
    assert w.epw_member is None and w.filename=='a.epw' and w.archive_sha256==w.epw_sha256


@pytest.mark.parametrize('dt',[60,120,300,900,3600])
def test_interpolation_against_explicit_minute_samples(dt):
    a=np.array([2.,-3.,5.,0.]); prev=7.; n=dt//60
    expected=np.array([np.linspace(p,v,61)[1:].reshape(-1,n).mean(1) for p,v in zip(np.r_[prev,a[:-1]],a)])
    result=interval_forcing(a,dt,mode='minute_endpoint_mean',previous_C=prev)
    np.testing.assert_allclose(result,expected,rtol=0,atol=2e-15)
    np.testing.assert_allclose(result.mean(1), np.r_[prev,a[:-1]]+(a-np.r_[prev,a[:-1]])*61/120,atol=2e-15)
    assert not result.flags.writeable


def test_first_hour_policy_and_held():
    a=[2.,4.,8.]
    np.testing.assert_array_equal(interval_forcing(a,900,mode='hourly_held'),np.repeat(np.array(a)[:,None],4,axis=1))
    x=interval_forcing(a,3600,mode='minute_endpoint_mean',previous_C=8.)
    y=interval_forcing(a,3600,mode='minute_endpoint_mean',previous_C=2.)
    assert x[0,0]!=y[0,0]; np.testing.assert_array_equal(x[1:],y[1:])


def test_constant_and_recorded_transition():
    np.testing.assert_array_equal(interval_forcing([5.,5.],60,mode='minute_endpoint_mean',previous_C=5.),np.full((2,60),5.))
    x=interval_forcing([2.],60,mode='minute_endpoint_mean',previous_C=2.5)
    # Recorded EP06 January 12 16:38, 16:39, 16:40 dry-bulb samples.
    np.testing.assert_allclose(x[0,37:40],[2.1833333333333336,2.175,2.166666666666667],rtol=0,atol=1e-14)


@pytest.mark.parametrize('a,dt,mode,prev', [([],60,'hourly_held',None),([np.nan],60,'hourly_held',None),([[1]],60,'hourly_held',None),([1],0,'hourly_held',None),([1],7,'hourly_held',None),([1],True,'hourly_held',None),([1],30,'minute_endpoint_mean',0),([1],60,'minute_endpoint_mean',None),([1],60,'minute_endpoint_mean',np.inf),([1],60,'hourly_held',0),([1],60,'bad',None)])
def test_invalid_forcing(a,dt,mode,prev):
    with pytest.raises(ValueError): interval_forcing(a,dt,mode=mode,previous_C=prev)
