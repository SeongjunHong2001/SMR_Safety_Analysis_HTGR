# 입력과 시나리오 작성

시나리오는 **초기 운전조건**, **시간에 따른 입력 변화**, **계산 종료 시각**을 함께 정의한다.
초기값은 `conditions`, 이후의 변화는 `inputs`, 풀이 방법과 시간 설정은 `solution`에 둔다.
예를 들어 400초에 유량을 낮추려면 초기 유량은 정격값으로 두고 시간표에 변경 시각과 목표값을 적는다.

## 1. 기준 시나리오 복사

프로젝트 최상위의 PowerShell에서 다음 명령으로 예제를 복사한다.

```powershell
Copy-Item config/scenarios/flow_table_linear.yaml config/scenarios/flow_reduction.yaml
```

새 파일은 터미널 목록에 `flow_reduction.yaml`로 표시된다. YAML의 `name`을 바꿔도 목록의 이름은 파일명을 따른다.
이 예제는 `system_loop` 조건이며 `conditions.system_loop` 안의 다음 초기값을 유지한다.

| 항목 | 초기값 |
| --- | --- |
| `reactor.thermal_power_W` | `350000000` (350 MW) |
| `circulator.mass_flow_kg_s` | `157.1` (kg/s) |

다른 초기조건을 사용하려면 이 값과 아래 시간 표의 첫 값을 함께 맞춰야 한다.

## 2. 유량 변화와 계산 시간 지정

복사한 파일의 **기존 `inputs` 블록 전체를 다음으로 교체**한다. `inputs`를 하나 더 추가하지 않는다.

```yaml
inputs:
  main_circulator.mass_flow:
    unit: kg/s
    interpolation: linear
    data:
      - [0, 157.1]
      - [400, 157.1]
      - [420, 141.39]
```

각 줄은 `[시간(초), 유량(kg/s)]`이다. 0–400초에는 157.1 kg/s를 유지하고 400–420초에 141.39 kg/s까지 직선으로 낮춘다.
410초의 지정 유량은 149.245 kg/s다. 420초 이후에는 마지막 값인 141.39 kg/s를 유지한다.
온도와 압력은 지정 유량에 대한 계산 결과다.

복사한 파일의 `solution`에서는 다음 값만 확인한다. 나머지 허용오차와 수치 판정 설정은 유지한다.

| 위치 | 값 | 의미 |
| --- | --- | --- |
| `solution.method` | `steady_then_transient` | 정상상태를 구한 뒤 시간에 따른 변화를 계산 |
| `solution.hold_transient.t_end_s` | `400` | 입력이 바뀌기 전 유지 구간의 끝 |
| `solution.transient.t_end_s` | `600` | 변경 후 응답을 관찰할 마지막 시각 |

유지 구간도 실제로 계산한다. 여러 입력을 함께 바꾸면 **가장 먼저 변화하는 시각**을 유지 구간의 끝으로 정한다.
출력과 유량을 함께 바꾸려면 하나의 `inputs` 아래에 두 대상을 나란히 둔다.

## 3. 변화 형태와 작성 조건

`interpolation`은 표의 두 점 사이 값을 정한다. 위 표에 적용하면 다음과 같이 동작한다.

| 값 | 400–420초의 동작 | 첫 변화 시각 |
| --- | --- | --- |
| `linear` | 일정한 속도로 감소 | 400초 |
| `half_cosine` | 시작과 끝에서 변화가 완만한 곡선으로 감소 | 400초 |
| `previous` | 이전 값을 유지하다 420초에 즉시 감소 | 420초 |

같은 표에서 `previous`로 바꾸면 유지 종료 시각도 420초로 맞춰야 한다.
**400초에 즉시 낮추려면** `previous`와 `[0, 157.1]`, `[400, 141.39]` 두 점을 사용하고 유지 종료 시각을 400초로 둔다.

출력은 `core.power`·`W`, 유량은 `main_circulator.mass_flow`·`kg/s`로 작성한다. 유량 입력은 폐루프 `system_loop`에서만 지원한다.
유량 변화 예제는 `flow_table_linear.yaml`에 있다. 이 `inputs` 형식은 이력을 직접 지정한다.
측정값에 따른 PI 제어와 장치 보호 사건은 아래의 `transient` 경로에서 설정한다.

표에는 두 점 이상을 적고 시간은 0부터 순서대로 증가시킨다. 첫 값은 초기조건과 같아야 하며 출력은 0 이상, 유량은 0보다 커야 한다.
입력 시각은 계산 종료를 넘을 수 없다. 마지막 계단 변화는 종료 시각보다 앞에 둬야 그 뒤의 응답을 계산할 수 있다.
숫자는 단위에 맞춰 쓴다. 350 MW는 `350000000` 또는 `3.5e+8` W이며 `350` W와 다르다.
기존 `events` 형식도 지원하지만 같은 대상에 `events`와 `inputs`를 함께 지정할 수는 없다.

## 4. 실행과 설정 조정

터미널에서 새 파일을 선택한다. 메뉴 없이 실행하려면 다음 명령을 사용한다.

```text
python main.py --scenario flow_reduction.yaml --condition system_loop --calibration config/calibration/s0_pressure_loss_K.yaml --output-dir output/results/flow_reduction
```

형상·초기조건이 같은 보정 파일은 `--calibration <파일>`로 적용한다. 터미널에서는 적용 여부를 묻는다.
보정 K는 초기 설계조건의 압력손실 목표에 맞춘 계수다. 형상이나 초기 운전점을 바꿨다면 다시 보정해야 하며,
미래의 출력·유량 표만 바꾸는 경우에는 초기조건이 달라지지 않는다.
`python main.py --calibrate`는 기본 폐루프 조건의 보정 파일을 갱신한다. 다른 초기조건은 해당 `--scenario`·`--condition`을 지정해 보정한다.

진행 로그는 `config/simulation.yaml`의 `progress_logging.every_steps`에 정한 누적 수용 스텝마다 출력한다 (기본 5).
수용 스텝은 적분기가 채택한 계산이다. 로그 간격 변경은 다음 계산부터 적용된다.
로그 간격은 계산 간격이나 CSV 저장 간격을 바꾸지 않는다. 시작·완료·재시도 메시지는 별도로 표시한다.

| 설정·표시 | 의미 |
| --- | --- |
| 로그의 `step` / `t` | 전체 계산의 누적 수용 스텝 / 시뮬레이션 시각 |
| 로그의 `dt` / `wall` | 한 스텝에서 진행한 모의 시간 / 해당 적분 구간의 실제 경과 시간 |
| 로그의 `RETRY` | 그 시도를 채택하지 않고 다시 계산함. 메시지 하나만으로 전체 실패를 뜻하지는 않음 |
| `solution.transient.max_step_s` | 변경 후 계산에서 한 스텝이 진행할 수 있는 최대 시간 |
| `solution.transient.rtol` / `atol` | 스텝 오차를 판단할 상대·절대 허용 기준 |

진행률 백분율은 현재 적분 구간 기준이다. 입력 표의 점에서 구간이 바뀌면 백분율은 다시 시작할 수 있다.
빠른 변화를 더 자세히 보려면 최대 스텝과 허용오차를 검토하고 결과가 얼마나 달라지는지 비교한다.

시간 적분의 기본 방법은 가변 간격 DASSL이다. 고정 간격 Backward Euler를 사용하려면 기존 YAML의 해당 블록에 `method: BackwardEuler`를 지정한다.

| 대상 | 방법 설정 | 스텝 설정 (초) |
| --- | --- | --- |
| 합성 데모 (`python main.py --demo`) | `solver.method` (`config/solver.yaml`) | `solver.dt` |
| 시나리오 유지 구간 | `solution.hold_transient.method` | `solution.hold_transient.dt_initial_s` |
| 입력표·장치 사건 과도 | `solution.transient.method` | `solution.transient.dt_initial_s` |

장치 사건 과도에서는 `conditions.<조건>.transient_solution.method`로 조건별 선택도 가능하다.
Backward Euler는 스텝 상한과 하한을 적용한 간격을 유지하고, 사건 시각이나 구간 끝에 맞춰 마지막 스텝을 줄인다.
오차 기반 스텝 조절은 DASSL에서 사용한다. Backward Euler는 해당 간격의 Newton 풀이가 실패하면 실패 시각을 보고한다.

공통 형상은 `config/geometry.yaml`, 운전 자료·초기 추정은 `config/operation.yaml`에 있다.
`--config-dir`는 이 파일들과 `simulation.yaml`, `scenarios/`를 함께 갖춘 입력 폴더를 지정한다.
물성·가정·보정 파일의 상대 경로는 프로젝트 최상위 기준이다. `--assumptions <파일>`은 누락된 값만 채우며 `config/solver.yaml`은 합성 데모 전용이다.

## 5. 결과 확인

계산 직후 결과 메뉴가 열리면 **[1] 계산 요약**에서 검사 결과와 수행 여부를 먼저 확인한다.
**[3] 그래프 그리기**에서 `연료 온도`, `압력`, `유량`처럼 항목을 검색하고 표시된 번호를 쉼표로 구분해 입력한다. 검색어를 비우면 전체 목록을 볼 수 있다.
메뉴에서 선택 가능한 전체 시간 범위를 확인하고 시작과 끝을 입력한다. `30초, 2시간`이나 `30s, 2h`처럼 단위를 붙일 수 있고, 숫자만 쓰면 초다. Enter를 누르면 전체 구간을 그린다.
표시 방식은 **원래 값**, **계산 시작값에서 달라진 양**, **0–1 정규화** 중에서 선택한다.
원래 값과 변화량은 단위별로 축을 나눈다. 정규화는 각 항목의 선택 구간 최솟값을 0, 최댓값을 1로 바꿔 한 축에 그린다. 값이 일정한 항목은 0에 표시한다.
축과 범례는 영어로 표시한다. **선만 그리기**를 선택하면 저장 시점을 나타내는 점이 빠진다.
그래프는 해당 결과 폴더의 `figures/`에 저장된다. 명령줄에서는 `--normalize`, `--start 30s --end 2h`, `--line-only`를 사용할 수 있다.

이전 계산은 주 메뉴 **[3] 저장된 결과 보기·그래프**에서 연다.
장치 사건 과도(`--transient`)는 적분 직후 원시 상태 `*_states.npy`와 그 설명 파일 `*_raw.json`을 저장한다.
최종 검사까지 완료되면 파생값 `*_outputs.npy`와 판정 `*_meta.json`을 공개한다.
두 배열은 모든 수용 시점과 구간 경계의 직전 상태 또는 파생값을 보존한다. 종료 전에 원시 이력이 공개됐다면 결과 메뉴에서 다시 열 수 있다.
로그의 `[results/...]`에서 적분·원시 저장·수지·범위 검사·판정과 결과 생성의 시간을 확인한다.
`*_meta.json`에는 단위·입력·검사 결과가 있고, 메뉴의 `execution.json`에는 실행 종료 상태, 파일 완성 여부, 판정이 별도 항목으로 있다.

결과 메뉴에서 **주요 계산 결과**는 장치 응답, **전체 계산 상태**는 적분한 변수 자체를 보여준다.
폐루프의 공통 압력은 상태 변수 `p_sys`, 순환기 승압은 파생값 `main_circulator.pressure_rise`다.
정상·유지·지정 입력 계산과 기존 실행의 CSV도 여기에서 열 수 있다.
장치 사건 결과는 메뉴 **[5] CSV 내보내기** 또는 명령줄로 필요한 변수만 내보낼 수 있다.

```powershell
python -m hamster.results output/results/06_S2_PCC_input_benchmark_30s_meta.json --export-csv s2_pressure_rise.csv --variables main_circulator.pressure_rise --every 1
```

위 경로는 명령줄 기본 결과 폴더의 예시다. 메뉴로 실행했으면 실제 실행 폴더 경로를 사용한다.
`--series states`로 원시 상태를 선택할 수 있다. `--every 1`이면 모든 수용 시점을 내보낸다.
간격을 생략하면 시나리오의 `output_every`를 사용한다. 간격을 늘려도 시작·종료, 구간 경계 인접 수용점과 선택 변수의 수용점 극값을 함께 내보낸다.
원시 배열에 별도로 보존한 경계 직전 값은 배열을 직접 그래프로 열 때 표시한다.

유량 감소 예제는 다음 순서로 읽는다.

1. `control.m_dot_kg_s`가 지정한 시각과 값으로 바뀌는지 확인한다. 출력 이력을 함께 지정한 경우에는 `control.Q_core_W`도 확인한다.
2. 변경 전의 온도·압력이 거의 일정한지 본다. 이때부터 큰 변화가 있으면 입력 변화와 별개로 초기상태를 확인한다.
3. `core.solid.T_fuel_max`, `rpv.T_max` 등을 같은 시간축에서 비교한다. 반응 시작 시각과 최종값·최솟값·최댓값을 함께 본다.

유량이나 출력을 바꾸는 시험에서는 최고온도가 변경 전 초기값일 수도 있다. 최고온도 하나만 비교하면 이후의 냉각 차이를 놓칠 수 있다.
온도는 고체에 저장된 열의 영향도 받으므로 출력 감소 비율과 온도 감소 비율이 같다고 가정하지 않는다.

`comparison`은 참고값과의 비교, `acceptance`는 온도 등에 정한 상한이다. 메뉴와 `--scenario` 결과에서 `numerical_acceptance`는 초기상태와 질량·에너지 검사 결과를 담는다. 장치 사건 과도의 판정은 아래 `judgement` 항목을 확인한다.
파일이 생성됐어도 검사가 실패할 수 있으며, 모든 수행 항목이 `PASS`여도 실제 장치와의 일치까지 검증된 것은 아니다.

## 입력 오류가 날 때

| 메시지·상황 | 확인할 곳 |
| --- | --- |
| `first value must match` | `conditions`의 초기값과 시간 표의 0초 값, 단위 |
| `hold_transient.t_end_s must equal` | 보간 방법에 따른 첫 변화 시각과 유지 종료 시각 |
| `conflicting writers` | 같은 대상에 남아 있는 `events`와 `inputs` |
| 보정 입력 지문 불일치 | 보정할 때와 현재의 형상·초기조건. 바뀐 조건으로 재보정 |

수치 풀이가 실패하면 메뉴 실행은 `run.log`, 명령행 실행은 화면에 남은 오류 메시지를 입력과 함께 확인한다.
파일 누락이나 입력 오류는 종료 코드 2, 풀이·판정 실패는 3으로 끝난다. 0은 수행한 검사 통과를 뜻한다.
종료 코드 0인 경우에도 검사 수행 여부를 함께 확인한다.
모델 가정은 [모델 안내](model.md)를 참고한다. 영문 Word 매뉴얼과 문서 생성 도구는 로컬 PC에서 별도로 관리한다.


## 장치 사건과 물리 과도해석

`config/scenarios/transient_cases.yaml`은 `solution.method: transient`를 사용하는 물리 모델 예제다.
우선 세 조건의 사건 순서와 계산 범위은 [모델 안내](model.md#우선-검토-사례)에 있다.

| 입력으로 구분할 사례 | 실행 조건 | 먼저 볼 출력 |
| --- | --- | --- |
| 파단을 동반한 감압 전도냉각 초기 응답 | `break_depressurization` | `p_sys`, `break.m_dot`, `core.power.P_total`, 트립·출력 감소 시각 |
| 파단 경계가 없는 가압 전도냉각 초기 응답 | `natural_circulation` | `p_sys`, `main_circulator.m_dot`, `core.power.P_total` |
| 주순환기 트립에 의한 강제유량 감소·상실 | `circulator_trip` | `main_circulator.omega`, `main_circulator.m_dot`, 저유량 검출·출력 감소 시각 |

시간표로 지정한 유량 감소는 `flow_table_linear.yaml`과 `--scenario` 경로를 사용한다. 트립으로 계산한 유량은 `main_circulator.m_dot`에서 확인한다.

`initial_condition: steady_state/system_loop`로 정상 초기조건을 지정하고 `overrides`에 모델·경계 신호를 둔다.
`events`는 해당 조건 안에 작성하며, 지정 시각의 사건과 출력 임계값을 통과할 때의 사건을 지원한다.

```yaml
conditions:
  my_trip:
    initial_condition: steady_state/system_loop
    overrides:
      circulator: {boundary_type: inertia, heat_model: shaft_power}
    end_time_s: 20
    events:
      - {name: trip, time_s: 1.0, action: main_circulator.trip}
```

이 예는 전체 입력 파일이 아니다. `transient_cases.yaml`의 풀이 설정과 필요한 장치 입력을 함께 사용한다.
조건 사건은 `{name: scram, trigger: {output: main_circulator.m_dot, below: 125.0}, delay_s: 0.5, action: core.power.shutdown, required: true}`처럼 적는다.
`delay_s`는 지정 시각 또는 조건 검출 시각부터의 지연이다. `required: true` 사건이 종료 시각까지 발생해야 판정을 통과한다.
보호 임계값은 유한한 수로 쓰며 사건 이름은 한 조건에서 중복할 수 없다.
노심은 `reactor.power_mode: specified_total`을 사용한다. 보호 사건의 `core.power.shutdown`은 발동 시각부터 지정 총열출력 표를 적용한다.
기본 표는 `operation.reactor.shutdown_power_history`다. 조건별로 `overrides.reactor.shutdown_power_history`에서 덮어쓸 수 있다.
표는 `type: table`과 `t_s`, `values`를 사용한다. 첫 점은 0초·1이고, 이후 값은 감소하거나 유지되며 0 이상이다. 마지막 값은 1보다 작아야 한다.
사건과 무관한 출력 감소·증가는 `overrides.reactor.power_history`(초기 출력 대비 비율)로 지정한다.
같은 조건에서 보호에 따른 출력표와 독립 출력 이력을 동시에 사용할 수 없다.
보호 사건은 매 수용 스텝에서 검사하며, 교차 시각을 보간해 다시 적분한 뒤 사건을 적용한다.
교차 시각의 정확도는 계산 간격과 허용오차에 영향을 받는다.

장치 사건 예제는 CLI에서 `--transient <파일> --condition <조건>`으로 실행한다.
장치 사건 시나리오를 메뉴에 등록할 때는 `terminal.assumption_files`에 적용할 가정 파일의 경로 또는 경로 목록을 적는다. 가정 파일이 필요 없으면 `[]`를 쓴다.
메뉴는 이 값을 `--assumptions`로 전달하며, `terminal.calibration_files.<조건>`에 지정한 보정 파일은 적용 여부를 묻는다.
PI 제어, SG-R, RCCS-1의 선택 키와 미확보 입력은 [모델 안내](model.md)에 있다.
미확보 입력은 실행 전에 보고하며, `test_only_transient_inputs.yaml`은 코드 확인용 합성 값이다.
실제 장치 자료를 대신하는 검증 데이터로 사용하지 않는다.

문헌 추정 입력은 `--assumptions config/assumptions/mhtgr350_literature_estimates.yaml`로 적용한다.
기준 YAML의 `null`만 채운다. 결과 `assumptions`는 조립 영역과 선택 모델에 해당하는 추정값의 출처 파일·키·값을 기록한다.
영역 밖 또는 비활성 모델의 입력 키는 `assumptions_outside_domain`에서 확인한다.
추정 파일의 `meta.evidence`에서 출처·URL·범위·변환·추가 가정을 확인한다. 합성 시험 파일과 함께 쓰지 않는다.
이 입력은 `feature_matrix`의 MCSS·UPTPS 네 층 두께까지 공학 추정으로 채운다.
문헌에서 확보하지 못한 수치는 `meta.evidence.structure_layer_thicknesses`에 추정 이유·열저항·질량·민감도 범위를 기록한다.
적용값과 남은 한계는 [문헌 추정 입력 안내](model.md#문헌-추정-입력-적용-2026-12-01)를 참고한다.

`acceptance`에 등록되지 않은 계산량 이름이나 유한하지 않은 한계값을 쓰면 오류로 처리한다.
장치 과도에서는 초기 정상조건의 `acceptance`를 상속하지 않는다. 각 과도 조건에 RPV·컴팩트 온도 등의 평가 한계를 적는다.
`conservation_acceptance`로 `mass_error_rel_max`, `energy_error_rel_max`의 양의 한계를 조정할 수 있다.
기본 한계는 각각 1e-4와 1e-3이다.
최대값 판정과 범위 검사는 CSV 출력 간격과 관계없이 수용 계산점과 불연속 시각 양쪽을 사용한다.
`*_meta.json`의 `judgement`에서 `acceptance`, `conservation`, `required_events`, `range_pass`를 확인한다.
`events`의 `detected_at`과 `fired_at`은 각각 보호 조건을 검출한 시각과 지연을 적용한 동작 시각이다.
장치 사건의 주요 계산 결과에서 `core.solid.T_fuel_max`는 컴팩트 중심온도 추정값이며 압력용기 최고온도는 `rpv.T_max`다.
