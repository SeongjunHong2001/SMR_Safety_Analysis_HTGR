"""Readable names for common saved quantities and events."""

_VARIABLES = {
    'p_sys': ('1차 계통 압력', 'Primary system pressure'),
    'core.solid.T_fuel_max': ('최고 연료 온도 (컴팩트 중심)', 'Peak fuel temperature (compact center)'),
    'rpv.T_max': ('최고 원자로용기 온도', 'Peak reactor vessel temperature'),
    'upper_plenum.T_he': ('상부 플레넘 헬륨 온도', 'Upper plenum helium temperature'),
    'lower_plenum.T_he': ('하부 플레넘 헬륨 온도', 'Lower plenum helium temperature'),
    'core.power.P_total': ('원자로 열출력', 'Reactor thermal power'),
    'main_circulator.m_dot': ('주순환기 헬륨 유량', 'Main circulator helium flow'),
    'upper_plenum.p': ('상부 플레넘 압력', 'Upper plenum pressure'),
    'lower_plenum.p': ('하부 플레넘 압력', 'Lower plenum pressure'),
    'core.fluid.T_outlet_mixed': ('노심 출구 혼합 헬륨 온도', 'Mixed core outlet helium temperature'),
    'rpv.Q_from_rpv_rccs': ('용기–공동냉각계통 열전달률 (용기 유입 기준)',
                            'Vessel–RCCS heat flow (positive into vessel)'),
    'sg.reduced.Q_from_helium': ('헬륨에서 증기발생기 전열관으로 전달되는 열률',
                                 'Helium-to-steam-generator wall heat flow'),
    'sg.reduced.Q_to_retained_secondary': ('증기발생기 잔류 물·증기로 전달되는 열률',
                                          'Steam-generator retained inventory heat flow'),
    'sg.reduced.Q_removed': ('증기발생기 외부 방열률', 'Steam-generator external heat removal'),
    'sg.secondary.Q_removed': ('증기발생기 2차측 방열률', 'Steam-generator secondary heat removal'),
    'relief_valve.m_dot': ('1차측 방출밸브 헬륨 방출 유량', 'Primary relief valve helium discharge'),
    'relief_valve.x': ('1차측 방출밸브 개도', 'Primary relief valve opening'),
    'sg.retained_secondary.T_max': ('증기발생기 잔류 물·증기 최고온도', 'Peak retained inventory temperature'),
}

COMMON_VARIABLES = tuple(_VARIABLES)

_COMPONENTS = {
    'core.fluid.average': ('노심 평균 채널', 'Average core channel'),
    'core.fluid.hot': ('노심 고온 채널', 'Hot core channel'),
    'core.fluid.bypass': ('노심 우회 채널', 'Core bypass channel'),
    'core.solid.average': ('노심 평균 채널', 'Average core channel'),
    'core.solid.hot': ('노심 고온 채널', 'Hot core channel'),
    'main_circulator': ('주순환기', 'Main circulator'),
    'mc_discharge_plenum': ('순환기 토출 플레넘', 'Circulator discharge plenum'),
    'sg.helium': ('증기발생기 1차측', 'Steam-generator primary side'),
    'sg.wall': ('증기발생기 전열관', 'Steam-generator wall'),
    'sg.retained_secondary': ('증기발생기 잔류 물·증기', 'Steam-generator retained inventory'),
    'sg_inlet_plenum': ('증기발생기 입구 플레넘', 'Steam-generator inlet plenum'),
    'sg_outlet_plenum': ('증기발생기 출구 플레넘', 'Steam-generator outlet plenum'),
    'rpv': ('원자로용기', 'Reactor vessel'),
    'hs_hs10': ('상부 헤드 열구조', 'Upper head heat structure'),
}

_QUANTITIES = {
    'T': ('온도', 'temperature'),
    'T_max': ('최고온도', 'peak temperature'),
    'T_he': ('헬륨 온도', 'helium temperature'),
    'T_inner': ('안쪽 표면 온도', 'inner surface temperature'),
    'T_outer': ('바깥쪽 표면 온도', 'outer surface temperature'),
    'T_fuel': ('연료 온도', 'fuel temperature'),
    'T_block': ('흑연 블록 온도', 'graphite block temperature'),
    'T_compact_center': ('연료 컴팩트 중심 온도', 'fuel compact center temperature'),
    'p': ('압력', 'pressure'),
    'p_fluid_cell': ('셀 압력', 'cell pressure'),
    'pressure_rise': ('승압', 'pressure rise'),
    'm_dot_inlet': ('입구 유량', 'inlet flow'),
    'm_dot_fluid_face': ('셀 경계 유량', 'cell-face flow'),
    'mass_kg': ('질량', 'mass'),
}

_EVENTS = {
    'sg_isolation': ('증기발생기 2차측 격리', 'Steam-generator secondary isolation'),
    'scram_insertion_start': ('제어봉 삽입 시작', 'Control rod insertion starts'),
    'primary_relief_open': ('1차측 방출밸브 개방', 'Primary relief valve opens'),
    'primary_relief_reseat': ('1차측 방출밸브 닫힘', 'Primary relief valve closes'),
}


def variable_label(name: str, *, korean=True) -> str:
    lang = 0 if korean else 1
    if name in _VARIABLES:
        return _VARIABLES[name][lang]
    base, bracket, index = name.partition('[')
    if bracket and (not index.endswith(']') or '.' in index):
        return name
    component, _, quantity = base.rpartition('.')
    if component not in _COMPONENTS or quantity not in _QUANTITIES:
        return name
    label = f'{_COMPONENTS[component][lang]} {_QUANTITIES[quantity][lang]}'
    return f'{label} [{index}' if bracket else label


def event_label(name: str, *, korean=True) -> str:
    base, _, suffix = name.rpartition('_')
    if suffix.isdecimal() and base in _EVENTS:
        return f'{_EVENTS[base][0 if korean else 1]} ({suffix})'
    return _EVENTS.get(name, (name, name))[0 if korean else 1]
