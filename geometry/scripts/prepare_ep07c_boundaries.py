#!/usr/bin/env python3
"""Annex 58 Experiment 1: interval-ending boundary/observation CSVs, no solver execution."""
import argparse, csv, ctypes as ct, ctypes.util, datetime as dt, hashlib, json, math, pathlib, struct, tempfile, zipfile

ARCHIVE_SHA='0e5759ef7cfe59f7b93b89321c10864886187bf62de95c9c1a76f432e5049f50'
TZ=dt.timezone(dt.timedelta(hours=1))
def stamp(s): return dt.datetime.fromisoformat(s).replace(tzinfo=TZ)
START=stamp('2013-08-21T00:00:00'); END=stamp('2013-10-01T00:00:00')
PHASES=[('initialization','2013-08-21',48,30),('constant_30','2013-08-23',168,30),('ROLBS','2013-08-30',360,None),('reinitialization','2013-09-14',144,25),('free_float_to_logged_end','2013-09-20',168,None),('post_logged_end','2013-09-27',96,None)]
WEATHER=['ambient_C','ghi_W_m2','dhi_W_m2','vertical_n_W_m2','vertical_e_W_m2','vertical_s_W_m2','vertical_w_W_m2','lw_horizontal_W_m2','lw_west_W_m2','wind_m_s','wind_direction_deg','rh_pct','ground_0cm_C','ground_50cm_C','ground_100cm_C','ground_200cm_C']
W_SOURCE=['Ambient temperature','Solar radiation: global horizontal','Solar radiation: diffuse horizontal',*[f'Solar radiation: global vertical ({a})' for a in ('north','east','south','west')],'Longwave radiation horizontal','Longwave radiation vertical west','Wind speed','Wind direction','Relative humidity',*[f'Ground temperature ({d}cm)' for d in (0,50,100,200)]]
H_SUFFIX=['attic_east_AT','attic_west_AT','cellar_AT','living_AT_h67cm','living_AT_h125cm','living_AT_h187cm','corridor_AT','bath_AT','child_AT','kitchen_AT','doorway_AT','bedroom_AT','living_rH_h125cm','westfacade_S_IS_T','westfacade_S_IS_HF','westfacade_S_BL1_T','westfacade_S_BL1_HF','westfacade_S_ES_T','heat_elP_living_room','heat_elP_bath_room','heat_elP_children_room','heat_elP_kitchen','-Heat-Input-Kitchen','heat_elP_doorway','heat_elP_bedroom','vent_ODA_AT','vent_SUA_AT','vent_SUA_corr_AT','vent_EHA_AT','vent_SUA_VFR','vent_EHA_VFR','vent_SUA_fan_elP','vent_EHA_fan_elP','vent_thP']
H_NAMES=['attic_east_C','attic_west_C','cellar_C','living_67cm_C','living_C','living_187cm_C','corridor_C','bathroom_C','child_C','kitchen_C','lobby_C','bedroom_C','living_rh_pct','wall_inner_C','wall_inner_HF_W_m2','wall_layer1_C','wall_layer1_HF_W_m2','wall_outer_C','heater_living_W','heater_bathroom_W','heater_child_W','heater_kitchen_W','duct_kitchen_signed_W','heater_lobby_W','heater_bedroom_W','vent_outdoor_C','supply_raw_C','supply_corrected_C','exhaust_C','supply_m3_h','exhaust_m3_h','supply_fan_W','exhaust_fan_W','vent_thermal_W']
W_UNITS=['°C']+['W/sqrm']*8+['m/s','deg','%rel.H.']+['°C']*4
H_UNITS=['°C']*12+['%','°C','W/m²','°C','W/m²','°C']+['W']*7+['°C']*4+['m³/h']*2+['W']*3
HEAT=[s for s in H_NAMES if s.startswith('heater_')]
BOUND=['attic_east_C','attic_west_C','cellar_C','vent_outdoor_C','supply_raw_C','supply_corrected_C','supply_m3_h','exhaust_m3_h','duct_kitchen_signed_W']
OBS=[s for s in H_NAMES if s not in BOUND]
META=['interval_start','interval_end','dt_s','phase']

def require(ok,message):
    if not ok: raise ValueError(message)

def sha(data): return hashlib.sha256(data).hexdigest()
def file_sha(path):
    with open(path,'rb') as f:
        h=hashlib.sha256()
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def xlrd_rows(path):
    import xlrd
    book=xlrd.open_workbook(str(path),on_demand=True)
    try:
        sheet=book.sheet_by_index(0)
        for i in range(sheet.nrows):
            row=[]
            for j in range(sheet.ncols):
                cell=sheet.cell(i,j); v=cell.value
                if cell.ctype in (xlrd.XL_CELL_EMPTY,xlrd.XL_CELL_BLANK): v=None
                elif cell.ctype==xlrd.XL_CELL_DATE:
                    t=xlrd.xldate_as_datetime(v,book.datemode)
                    v=t.strftime('%Y-%m-%d' if j==0 else '%H:%M:%S')
                elif cell.ctype not in (xlrd.XL_CELL_TEXT,xlrd.XL_CELL_NUMBER): raise ValueError(f'Unsupported XLS cell {i},{j}: {cell.ctype}')
                row.append(v)
            yield row
    finally: book.release_resources()

def freexl_rows(path):
    # Linux alternative for reproduction without a Python XLS dependency.
    name=ctypes.util.find_library('freexl')
    if not name: raise RuntimeError('Install xlrd==2.0.2 or provide FreeXL.')
    class V(ct.Union): _fields_=[('i',ct.c_int),('d',ct.c_double),('s',ct.c_char_p)]
    class Cell(ct.Structure): _fields_=[('type',ct.c_ubyte),('v',V)]
    lib=ct.CDLL(name)
    lib.freexl_open.argtypes=[ct.c_char_p,ct.POINTER(ct.c_void_p)]
    lib.freexl_select_active_worksheet.argtypes=[ct.c_void_p,ct.c_ushort]
    lib.freexl_worksheet_dimensions.argtypes=[ct.c_void_p,ct.POINTER(ct.c_uint),ct.POINTER(ct.c_ushort)]
    lib.freexl_get_cell_value.argtypes=[ct.c_void_p,ct.c_uint,ct.c_ushort,ct.POINTER(Cell)]
    lib.freexl_close.argtypes=[ct.c_void_p]
    h=ct.c_void_p(); require(lib.freexl_open(str(path).encode(),ct.byref(h))==0,'FreeXL open failed')
    try:
        require(lib.freexl_select_active_worksheet(h,0)==0,'Missing primary sheet')
        nr=ct.c_uint(); nc=ct.c_ushort(); require(lib.freexl_worksheet_dimensions(h,ct.byref(nr),ct.byref(nc))==0,'Dimensions failed')
        for i in range(nr.value):
            row=[]
            for j in range(nc.value):
                z=Cell(); require(lib.freexl_get_cell_value(h,i,j,ct.byref(z))==0,'Cell read failed')
                if z.type==101: v=None
                elif z.type==102: v=z.v.i
                elif z.type==103: v=z.v.d
                elif z.type in (104,105,106,107,108): v=z.v.s.decode('utf-8')
                else: raise ValueError(f'Unsupported FreeXL cell type {z.type}')
                row.append(v)
            yield row
    finally: lib.freexl_close(h)

def formula_cache(data, house, minutes):
    """Read numeric BIFF8 FORMULA caches in the first sheet of the pinned XLS files.

    This intentionally supports the ordinary FAT layout of these six source files,
    not arbitrary XLS/CFB containers. The archive SHA is verified before use.
    No formulas are evaluated.
    """
    u16=lambda b,o: struct.unpack_from('<H',b,o)[0]
    u32=lambda b,o: struct.unpack_from('<I',b,o)[0]
    require(data[:8]==bytes.fromhex('d0cf11e0a1b11ae1'),'Not a CFB workbook')
    size=1<<u16(data,30)
    require(size in (512,4096),'Unsupported sector size')
    def sector(i):
        require((i+2)*size<=len(data),'CFB sector outside file')
        return data[(i+1)*size:(i+2)*size]
    ids=[i for i in struct.unpack_from('<109I',data,76) if i<0xfffffffa]
    require(len(ids)==u32(data,44),'Unsupported extended DIFAT')
    fat=[v for i in ids for v in struct.unpack('<%dI'%(size//4),sector(i))]
    def chain(i):
        seen=set(); parts=[]
        while i!=0xfffffffe:
            require(i<len(fat) and i not in seen,'Invalid CFB chain')
            seen.add(i); parts.append(sector(i)); i=fat[i]
        return b''.join(parts)
    directory=chain(u32(data,48)); workbook=None
    for pos in range(0,len(directory),128):
        e=directory[pos:pos+128]; n=u16(e,64)
        if n and e[:n-2].decode('utf-16le') in ('Workbook','Book'):
            length=struct.unpack_from('<Q',e,120)[0]
            require(length>=u32(data,56),'Unsupported mini-stream workbook')
            workbook=chain(u32(e,116))[:length]; break
    require(workbook is not None,'Workbook stream absent')
    def records(pos):
        while pos+4<=len(workbook):
            typ,n=struct.unpack_from('<HH',workbook,pos); pos+=4
            require(pos+n<=len(workbook),'Truncated BIFF record')
            yield typ,workbook[pos:pos+n]; pos+=n
            if typ==0x000a: return
        raise ValueError('Missing BIFF EOF')
    first=next((u32(v,0) for typ,v in records(0) if typ==0x0085),None)
    require(first is not None,'No first sheet offset')
    result={}
    for typ,v in records(first):
        if typ!=0x0006: continue
        row,col=struct.unpack_from('<HH',v)
        require(house=='O5' and row>=2 and col==35,'Unexpected formula location')
        require(v[12:14]!=b'\xff\xff','Non-numeric formula cache')
        value=struct.unpack_from('<d',v,6)[0]
        require(math.isfinite(value) and row not in result,'Invalid or repeated formula cache')
        result[row]=value
    expected=set()
    if house=='O5':
        if minutes==10:
            times=[stamp('2013-09-03T04:10:00')+dt.timedelta(minutes=10*i) for i in range(21)]
            times += [stamp('2013-09-03T08:10:00'),stamp('2013-09-03T08:20:00')]
        else:
            times=[stamp('2013-09-03T05:00:00')+dt.timedelta(hours=i) for i in range(3)]
        expected={int((t-START).total_seconds()/(minutes*60))+2 for t in times}
    require(set(result)==expected,f'{house} {minutes}min: unexpected formula coordinates')
    return result

def read_workbook(path,house,minutes,reader,cache):
    it=iter(reader(path)); header=next(it); units=next(it)
    source=W_SOURCE if house=='weather' else [house+s if s.startswith('-') else house+'_'+s for s in H_SUFFIX]
    names=WEATHER if house=='weather' else H_NAMES
    require(header==['Date','Time']+source,f'{path.name}: header mismatch')
    require(units==['dd.MM.yyyy','HH:mm:ss']+(W_UNITS if house=='weather' else H_UNITS),f'{path.name}: unit mismatch')
    out=[]; missing=[]; formulas=[]; step=dt.timedelta(minutes=minutes)
    for i,row in enumerate(it):
        require(len(row)==len(header),'Row width mismatch')
        t=stamp(str(row[0])+'T'+str(row[1])); require(t==START+i*step,f'Timestamp grid mismatch {path.name} {t}')
        record={}
        for n,v in zip(names,row[2:]):
            if n=='vent_thermal_W' and i+2 in cache:
                cached=cache[i+2]
                if v is not None and v!='':
                    require(isinstance(v,(int,float)) and math.isclose(v,cached,rel_tol=0,abs_tol=1e-10),f'Formula cache mismatch {path.name} {t}: {v!r} vs {cached!r}')
                else:
                    require(reader is freexl_rows,f'Unexpected missing cached value {path.name} {t}')
                formulas.append({'interval_end':t.isoformat(),'cached_W':cached})
                v=cached
            if v is None or v=='':
                missing.append((t.isoformat(),n)); v=None
            else:
                require(isinstance(v,(int,float)) and math.isfinite(v),f'Non-numeric or nonfinite {n} at {t}')
                v=float(v)
            record[n]=v
        out.append((t,record))
    require(len(out)==984*60//minutes+1 and out[-1][0]==END,'Unexpected extent')
    require(not missing,f'{path.name}: unexpected genuinely missing cells: {missing[:10]}')
    require(len(formulas)==len(cache),'Formula count mismatch')
    return out,missing,formulas,dict(zip(names,source))

def phase_for(t):
    for name,start,hours,setpoint in PHASES:
        s=stamp(start+'T00:00:00')
        if s<=t<s+dt.timedelta(hours=hours):return name,setpoint
    raise ValueError('Outside experiment')

def metadata(t,minutes):
    start=t-dt.timedelta(minutes=minutes); phase,sp=phase_for(start)
    return [start.isoformat(),t.isoformat(),minutes*60,phase],sp

def write_csv(path,columns,rows):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,lineterminator='\n'); w.writerow(columns); w.writerows(rows)
    return {'rows':len(rows),'sha256':file_sha(path)}

def stats(values):
    vals=list(values);return {'min':min(vals),'max':max(vals),'mean':math.fsum(vals)/len(vals)}

def run(archive,out,backend):
    require(file_sha(archive)==ARCHIVE_SHA,'Original archive checksum mismatch')
    if backend=='auto':
        try: import xlrd; backend='xlrd'
        except ImportError: backend='freexl'
    reader=xlrd_rows if backend=='xlrd' else freexl_rows
    out.mkdir(parents=True,exist_ok=True)
    report={'status':'PASS_interval_inputs_and_targets_not_solver_ready','archive_sha256':ARCHIVE_SHA,'source':{'creator':'Paul Strachan','publisher':'University of Strathclyde','year':2015,'doi':'10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228','licence':'CC BY 4.0','changes':'Renamed and partitioned channels, added time/phase/quality metadata; no measurement repair.'},'timezone':'+01:00 (fixed)','revision':'EP07-C parser correction 1','EP07A_correction':'26 O5 ventilation thermal-power cells previously labelled missing by FreeXL are numeric BIFF formula caches (23 ten-minute and 3 hourly); no genuine blanks in the six measurement sheets. These are derived observations, not independent measurements.','source_first_record':'prewindow; retained in report, excluded from interval files','primary_resolution_min':10,'hourly_resolution':'original supplied hourly values, not resampled','source_workbooks':{},'files':{},'phase_statistics':{},'prewindow':{},'quality_notes':{'O5_outage':'2013-09-03 04:00–08:24 from minute book; conservatively flag endpoints 04:00–08:30 (10min), 04:00–09:00 (60min); all O5 targets flag for review; do not score interpolated values.','ground_depth':'Source headers and sensor register agree at 0/50/100/200cm; specification differs. Do not use for soil until resolved.','post_logged_end':'Retained exploratory only. Blind state unknown after logged end.','duct':'Corrected supply and signed kitchen heat are model-derived from measured data including kitchen temperature; conditional replay, not strictly independent prediction. Raw alternative requires explicit duct model; do not combine methods.','mechanical_ventilation':'Supply living; exhaust bathroom and child, nominal equal split; measured imbalance not silently closed. No ventilation thermal-power channel as forcing.','heating':'Nominal heating-only setpoints on six heated zones; corridor has no heater. 70% convective, 30% radiative electric power. Retain residual electrical readings, no clipping.','weather':'Vertical measured global radiation retained directly; no DNI inferred; separate longwave measurements only horizontal and west.'}}
    with zipfile.ZipFile(archive) as z, tempfile.TemporaryDirectory() as tmp:
        require(z.testzip() is None,'ZIP CRC failure'); require(sum(not i.is_dir() for i in z.infolist())==68,'Archive file count mismatch')
        for minutes in (10,60):
            series={}
            for house in ('weather','N2','O5'):
                fn=f'Twin_house_exp1_weather_data_all_measurements_{minutes}min.xls' if house=='weather' else f'Twin_house_exp1_house_{house}_{minutes}min_ductwork_correction.xls'
                matches=[n for n in z.namelist() if n.rsplit('/',1)[-1]==fn]; require(len(matches)==1,'Workbook not uniquely found')
                data=z.read(matches[0]); p=pathlib.Path(tmp)/fn; p.write_bytes(data)
                cache=formula_cache(data,house,minutes); records,missing,formulas,mapping=read_workbook(p,house,minutes,reader,cache); series[house]=records
                key=f'{house}_{minutes}min'; report['source_workbooks'][key]={'file':matches[0],'sha256':sha(data),'records':len(records),'missing_vent_thermal_endpoints':missing,'formula_derived_vent_thermal':formulas,'channel_map':mapping}; report['prewindow'][key]={'interval_end':records[0][0].isoformat(),'values':records[0][1]}
            require(all([t for t,_ in series['weather']]==[t for t,_ in series[h]] for h in ('N2','O5')),'Cross-workbook alignment failure')
            wrows=[metadata(t,minutes)[0]+[v[n] for n in WEATHER] for t,v in series['weather'][1:]]
            name=f'weather_{minutes}min.csv'; report['files'][name]=write_csv(out/name,META+WEATHER,wrows)
            for house in ('N2','O5'):
                inputs=[]; targets=[]; phases={}; flow_delta=[]; correction_delta=[]; flags=0
                formula_endpoints={v['interval_end'] for v in report['source_workbooks'][f'{house}_{minutes}min']['formula_derived_vent_thermal']}
                for t,v in series[house][1:]:
                    m,sp=metadata(t,minutes); phase=m[-1]; post=phase=='post_logged_end'; outage=house=='O5' and stamp('2013-09-03T04:00:00')<=t<=stamp('2013-09-03T08:30:00' if minutes==10 else '2013-09-03T09:00:00'); flags+=outage
                    blind='unknown' if post else 'down' if house=='N2' or phase in ('initialization','reinitialization') else 'up'
                    mode='exploratory_measured_power' if post else 'heating_only_setpoint' if sp is not None else 'measured_power'
                    inputs.append(m+[int(outage),blind,mode,sp]+[v[n] for n in BOUND]+[v[n] if sp is None else None for n in HEAT])
                    score='exclude_initialization' if phase in ('initialization','reinitialization') else 'exclude_post_logged_end' if post else 'exclude_O5_outage_review' if outage else 'heating_energy' if sp is not None else 'room_temperature'
                    formula_flag=int(house=='O5' and t.isoformat() in formula_endpoints)
                    targets.append(m+[int(outage),score,formula_flag]+[v[n] for n in OBS])
                    phases.setdefault(phase,[]).append(v)
                    flow_delta.append(v['supply_m3_h']-v['exhaust_m3_h']); correction_delta.append(v['supply_corrected_C']-v['supply_raw_C'])
                require(flags==({10:28,60:6}[minutes] if house=='O5' else 0),'Outage flag count mismatch')
                key=f'{house}_{minutes}min'; report['phase_statistics'][key]={}
                for phase,start,hours,sp in PHASES:
                    vv=phases[phase];require(len(vv)==hours*60//minutes,'Phase length mismatch')
                    electric=math.fsum(v[n] for v in vv for n in HEAT)*minutes/60/1000
                    report['phase_statistics'][key][phase]={'hours':hours,'heater_kWh':electric,'duct_kitchen_signed_kWh':math.fsum(v['duct_kitchen_signed_W'] for v in vv)*minutes/60/1000,'supply_mean_m3_h':math.fsum(v['supply_m3_h'] for v in vv)/len(vv),'living_mean_C':math.fsum(v['living_C'] for v in vv)/len(vv)}
                report['source_workbooks'][key].update({'outage_flag_intervals':flags,'supply_minus_exhaust_m3_h':stats(flow_delta),'corrected_minus_raw_supply_K':stats(correction_delta)})
                name=f'{house}_inputs_{minutes}min.csv'; report['files'][name]=write_csv(out/name,META+['outage_review','south_blind','heating_mode','heated_zone_setpoint_C']+BOUND+HEAT,inputs)
                name=f'{house}_observations_{minutes}min.csv'; report['files'][name]=write_csv(out/name,META+['outage_review','evaluation_role','vent_thermal_is_formula']+OBS,targets)
    # Independent reference totals from the EP07-A archive audit (10min).
    expected={'N2':[83.36314965833334,300.81326495633334,85.56836059449999,299.54929573283334,.03899707633333333,.020723769333333336],'O5':[79.28998690733333,239.81310141666668,86.7056610695,257.577120874,.27129714516666664,.025951420333333336]}
    maxerr=max(abs(report['phase_statistics'][h+'_10min'][p[0]]['heater_kWh']-e) for h,arr in expected.items() for p,e in zip(PHASES,arr));require(maxerr<1e-8,'EP07-A energy regression mismatch');report['checks']={'energy_regression_max_kWh':maxerr,'exact_timestamp_alignment':True,'phase_duration_closure_hours':984,'no_genuinely_missing_cells':True,'formula_cache_coordinates_verified':True,'input_observation_roles_separated':True}
    (out/'manifest.json').write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')
    print(report['status']);print(f'10min intervals per house: {984*6}; hourly: 984; EP07-A energy delta {maxerr:.3e} kWh')
    for h in ('N2','O5'):
        k=h+'_10min'; s=report['source_workbooks'][k];print(f"{h}: flagged intervals {s['outage_flag_intervals']}; supply-exhaust {s['supply_minus_exhaust_m3_h']}; corrected-raw supply {s['corrected_minus_raw_supply_K']}")
    print('O5 formula-derived ventilation power: 23 ten-minute, 3 hourly; genuinely missing cells: 0')
    print(f'Saved: {out} (10 CSVs and manifest.json)')
    return report

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=pathlib.Path,required=True);p.add_argument('--output-dir',type=pathlib.Path,required=True);p.add_argument('--backend',choices=['auto','xlrd','freexl'],default='auto');a=p.parse_args();run(a.archive,a.output_dir,a.backend)
if __name__=='__main__':main()
