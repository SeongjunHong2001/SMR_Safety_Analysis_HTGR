# 모델·개발·검증 안내

HAMSTER는 주어진 운전조건에서 헬륨이 얼마나 흐르고, 장치 사이에서 열이 얼마나 이동하며,
그 결과 온도와 압력이 어떻게 바뀌는지 계산한다. 아래는 기본 예제에서 사용하는 모델과 계산 순서다.

## 계산 범위와 실행 순서

| 조건 | 계산 범위와 지정하는 경계조건 |
| --- | --- |
| `core_benchmark` | 노심·플레넘·상승관·압력용기. 입구 유량·온도와 출구 압력을 지정 |
| `system_loop` | 순환기·덕트·노심·증기발생기를 연결한 폐루프. 순환기 유량을 지정 |

노심 입구조건을 고정해 확인할 때는 `core_benchmark`, 순환하는 계통의 응답을 볼 때는 `system_loop`를 사용한다.
두 조건의 온도와 압력강하는 각각의 경계조건에 따라 달라진다.

실행기는 입력을 읽은 뒤 다음 순서로 계산한다.

1. **정상상태 계산**: 온도·압력이 변하지 않도록 유입·유출과 발생열·제거열이 균형을 이루는 상태를 찾는다.
2. **초기상태 재확인**: 시간 변화를 계산하는 식에서도 같은 상태가 유지되는지 확인한다.
3. **변경 전 유지**: 첫 입력 변화 시각까지 실제로 적분한다. 이 구간의 변화가 작아야 이후 응답과 구별하기 쉽다.
4. **입력 변화 적용**: 표에 따라 출력·유량을 바꾸면서 계산을 이어간다.
5. **수지와 한계 검사**: 질량·에너지 보존과 온도 등에 설정한 상한을 확인하고 결과를 저장한다.

정상상태 풀이 중에는 여러 후보값을 반복해서 확인한다. 로그의 `scaled_residual`은 방정식에 남은 불일치를
항목별 척도로 나눠 나타낸 값이다. 작아질수록 방정식을 더 잘 만족한다는 뜻이다. 실험값과의 비교는 별도로 수행한다.

초기 정상해는 실행 시작 시 구하며, 이후에는 입력 표의 시각마다 적분 구간을 나눠 직전 상태에서 이어 계산한다.
계단 입력이 바뀌면 연결조건을 새 입력에 맞춘다. 열을 저장하는 고체의 온도는 직전 값에서 이어진다.

## 기본 모델의 주요 가정

아래 값은 기본 예제의 설정이다. 실행에 사용한 값은 결과 JSON의 입력 정보와 함께 확인한다.

노심은 평균·고온·우회 유로로 나누고 높이 방향으로 17개 구간을 둔다. 그중 10개 구간에 연료가 있다.
출력 분포는 균일하고 우회 유량은 전체의 11 %로 고정한다.
연료 컴팩트·흑연 블록에 저장되는 열과 헬륨·주변 고체로 전달되는 열을 계산한다.
고온 유로에는 반경 방향으로 빠져나가는 열을 두지 않으므로 평균 유로와 비교할 때 이 차이를 고려한다.

헬륨은 이상기체 물성을 사용한다. 폐루프의 공통 압력 `p_sys`는 여러 장치에서 헬륨 밀도를 구할 때 공유하는 값이다.
장치 사이의 압력 차이는 유로의 압력손실과 순환기가 높여 주는 압력을 계산해 구한다.

| 장치 | 지정·보정하는 값 | 응답으로 계산하는 값과 생략한 과정 |
| --- | --- | --- |
| 순환기 | 유량 이력. 헬륨에 더해지는 열은 정격 3.1 MW를 기준으로 유량에 따라 변함 | 필요한 압력 상승량(승압). 모터 정지 후의 회전수·유량 감소 속도는 예측하지 않음 |
| 증기발생기(SG) | 물 온도 466.15 K. 초기 헬륨 출구 528.15 K에 맞춘 열전달계수 | 입력 변화 후 헬륨 출구 온도·제거열. 관벽·물의 축열과 상변화는 생략 |
| 압력용기(RPV) | 기본 S0는 벽 두께 방향을 한 온도로 표현하고 상·하부 헤드를 단열 처리. 선택 과도 조건에서는 공학 추정 두께로 HS-09·10 모델 사용 | 높이별 온도. 기본 S0는 벽 안팎 온도차를 계산하지 않음 |
| hot duct 벽·SG 용기 (`system_loop`) | HS-11 단열층·구조관, HS-13 용기 벽 다층 전도. SG 용기 외면은 자료가 없어 단열 [가정] | 벽 온도와 헬륨과 주고받는 열 |
| 용기 냉각(RCCS) | 303.15 K의 고정 온도 경계 | 용기에서 빠져나가는 열. 공기 순환과 패널 축열은 생략 |

SG 열전달계수는 헬륨과 물 사이에 열이 얼마나 잘 전달되는지 나타내며, 입력이 바뀐 뒤에도 초기값을 유지한다.
따라서 초기 출구 온도를 528.15 K로 맞췄더라도 과도 계산 중 출구 온도까지 고정되는 것은 아니다.
SG 형상은 PSID Amd.3–6의 350관·유효 길이 164.5 m·외면적 4020 m²를 사용하며 후속 439관 설계와 구분한다.

## 결과값이 뜻하는 것

`core.solid.T_fuel_max` 등으로 표시하는 연료 최고온도는 **컴팩트 중심온도 추정값**이다.
TRISO 입자 내부 커널 온도를 직접 구한 값과 구분해야 한다. RPV 온도도 벽 안팎의 온도차를 구한 결과는 아니다.

질량·에너지 보존 검사는 계산 내부의 일관성을 확인한다.
예를 들어 고체에서 헬륨으로 100 W가 이동했다면 고체에는 100 W의 손실, 헬륨에는 100 W의 유입으로 반영돼야 한다.
전체 에너지 검사에서는 외부에서 들어온 열과 빠져나간 열의 차이를 내부에 저장된 에너지 변화와 대조한다.

헬륨 질량을 비교할 때는 범위도 맞춰야 한다. 보존 검사에는 시간에 따라 실제로 계산하는 유로의 질량을 쓴다.
정체 공간을 더한 총재고 추정값은 설계 자료와 비교하기 위한 별도 값이다.
보존 오차가 작다는 사실과 실제 장치의 온도·압력을 정확히 예측한다는 사실은 서로 다른 확인 항목이다.

치수와 선택 근거는 [형상 파일](../config/geometry.yaml), 물성은 [물성 파일](../data/properties/r1_benchmark_properties.yaml)에 있다.
상세 식은 [유동](../physics/flow.py)·[압력손실](../physics/pressure_loss.py)·[열전달](../physics/heat_transfer/) 코드에서 확인한다.
노드·수식 통합 Excel은 로컬 검토 자료로 관리한다.

## 코드를 수정할 때

| 작업 | 확인할 구현 |
| --- | --- |
| 입력 이력 해석·검사 | `system/events.py`: 대상·단위·보간·변화 시각 검사 |
| 이력을 장치에 적용 | `system/builder.py`: 출력·유량 신호를 해당 장치에 연결 |
| 계산 순서·구간 처리 | `system/simulation.py`: 정상상태·유지·변경 후 계산과 판정 |
| 장치의 식·물성 변경 | `models/`, `physics/`: 상태·보존식과 물성·열전달 계산 |
| 저장 결과 조회·그래프 | `hamster/results.py`: 저장한 시계열을 읽어 표시 |
| 과도 모델·사건 재시작 | `system/transient.py`, `system/build_parts.py`: 모델 선택 조립, 신호 꺾임점·사건 재시작, 판정 (아래 과도 모델) |

같은 장치에서 다른 입력 이력을 시험할 때는 YAML만 바꾼다. 새 입력 대상을 지원하려면 입력 검사뿐 아니라
실제 장치에 값을 전달하는 연결과 그 값을 사용하는 물리 모델까지 확인한다.

계산기는 답을 찾는 동안 여러 후보 상태에서 식을 반복 평가한다.
따라서 식을 평가하는 함수는 전달받은 현재 상태를 읽어 계산하며, 그 도중 상태나 입력 이력을 바꾸지 않는다.
여러 장치가 같은 값을 사용하더라도 풀이 대상으로는 한 번만 등록한다. 연결 유량은 장치로 들어오는 방향을 양수로 둔다.
장치 사이의 열은 양쪽에 반대 방향으로 한 번씩 반영한다.

장치·연결을 추가하면 변수와 방정식 수, 중복 조건, 단위, 초기상태의 일관성과 보존 검사를 함께 확인한다.
온도는 K, 압력은 Pa(a), 유량은 kg/s를 사용한다. 열전달률 W는 초당 전달되는 에너지의 양이며 에너지 자체는 J로 나타낸다.
변수 목록은 [CSV](variable_registry.csv)가 기준이다. 코드 시험은 `python -m pytest -q`로 실행한다.
Excel 대조와 문서 표기 검사는 로컬 문서 작업 환경에서 수행한다.

## 검증 기록과 한계

구현 검사는 식·연결·보존이 의도대로 동작하는지 확인한다. 물리 검증은 보정에 쓰지 않은 실험 등 독립 자료와 계산 응답을 비교한다.
K나 열전달계수를 맞출 때 사용한 목표값과 일치하는 것만으로 독립 검증을 했다고 보지는 않는다.

다음은 **2026-11-28, `19d8a59` 기반 작업 사본**의 기록이다. 두 조건 모두 초기 출력 350 MW·유량 157.1 kg/s다.
노심 단독은 입구 532.15 K·출구 6.39 MPa(a), 폐루프는 하부 플레넘 6.3373 MPa(a)·SG 출구 528.15 K 보정 조건이다.

| 결과 | 노심 단독 | 폐루프 (보정 K) |
| --- | --- | --- |
| 노심 출구 / 컴팩트 최고온도 | 960.48 / 1124.66 K | 960.28 / 1119.19 K |
| 압력용기 최고온도 | 462.61 K | 462.46 K |
| 10초 유지, 수용 / 거절 스텝 | 12 / 0 | 12 / 0 |
| 최대 상대 질량 / 에너지 오차 | 4.2e-13 / 4.6e-13 | 4e-16 / 5.5e-10 |

수용 스텝은 오차 기준을 만족해 채택한 계산이고, 거절 스텝은 다시 계산해야 했던 시도다.
이 기록은 무외란 상태를 10초 유지하는 동안 변화와 보존 오차가 작았음을 보여준다.

아래는 폐루프 출력을 0.5초 동안 10 % 올리고 3초까지 계산한 시험이다. SG 열전달계수와 지정 유량은 고정했다.
`rtol`·`atol`은 수치 오차 허용 기준이다. 이를 작게 하고 최대 시간 간격도 줄여 결과가 얼마나 달라지는지 확인했다.

| rtol / atol | 최대 시간 간격 | 최종 상대 에너지 오차 |
| --- | --- | --- |
| 1e-5 / 1e-5 | 0.5초 | 8.90e-4 |
| 1e-6 / 1e-6 | 0.05초 | 2.13e-4 |
| 1e-7 / 1e-7 | 0.025초 | 3.26e-5 |

이 시험에서는 시간 간격과 허용오차를 줄일수록 에너지 오차가 감소했다. 다만 이 짧은 시험의 결과를 장시간 사고에 그대로 적용할 수는 없다.
`python -B scripts/audit_s0.py`로 수치 검사를 실행하면 `output/results/s0_numerical_audit.json`에 기록한다.
`--resume`은 코드·입력이 같은 기록만 재사용한다. 위 기록을 이후 코드 전체의 검증 결과로 보지 않는다.

위 시험은 시간 간격과 허용오차의 영향에 대한 확인이다. 노심 등의 계산 구간 수를 늘려도 결과가 일정해지는지 추가로 확인해야 하며, 독립 실험 비교도 남아 있다.
사고 해석에서는 아래 과도 모델을 사용한다. 장시간 저유량 계산과 독립 사고 자료 비교가 남아 있다.
비교 자료의 출처와 조건은 [자료 목록](../data/validation/benchmark/manifest.yaml)에 있다.

## 과도 모델

S0 정상상태 위에 과도 해석 모델을 붙였다. 모델은 시나리오 조건에서 고르며 모두 같은 순서로 계산한다.
builder 조립 → 정상 초기화 → 과도 시스템으로 이전 → 사건·꺾임점마다 재시작 적분 → 보존·범위 판정 → 결과 파일.

`tests/transient`에서 장치 모델, 사건 처리, 보존 및 대표 조건의 조립을 검사한다.
문헌 기반 추정값은 `config/assumptions/mhtgr350_literature_estimates.yaml`로 적용한다.
시험용 합성 입력은 코드 회귀시험에 쓴다. 현재 결과의 `verification_status.data_validated`는 `false`이며 독립 자료 비교가 남아 있다.

### 우선 검토 사례

| 검토 대상 | 조건 | 장치 사건과 모델 선택 |
| --- | --- | --- |
| 감압 전도냉각(DCC) 초기 응답 | `break_depressurization` | 하부 플레넘 파단으로 헬륨 방출. 1초에 순환기 트립, 2초에 스크램 |
| 가압 전도냉각(PCC) 초기 응답 | `natural_circulation` | 파단 경계 없이 주계통 재고 유지. 열린 MLSV 조건에서 1초 트립 및 1~6초 핵분열 출력 램프 적용 후 주루프 자연순환 계산 |
| 강제유량 감소·상실(LOFC) 응답 | `circulator_trip` | 관성 코스트다운과 MLSV 체크밸브를 사용. 유량이 125 kg/s 아래로 내려가면 0.5초 뒤 점동특성 스크램 |

세 조건은 `steady_state/system_loop`에서 시작한다. SG-0은 정상에서 맞춘 열전달계수와 고정 수온을, RCCS-0은 고정 온도 경계를 사용한다.
PCC·DCC 조건은 이 열제거 경계에서의 초기 응답을 다룬다. 장시간 전도냉각에서 최고온도와 발생 시각을 평가하려면 열제거 경계 보완과 독립 자료 비교가 필요하다.
파단 모델의 질량 유량은 방출 방향을 계산한다. 방출 후 공기 유입의 모델 범위는 [제외 항목](#이번-구현에서-제외한-것)을 참고한다.

문헌·공학 추정 입력과 S0 압력손실 보정을 사용한 기존 검산 기록이다.

| 조건 | 기본 종료 | 판정까지 확인한 시간 | 최대 상대 질량 오차 | 최대 상대 에너지 오차 |
| --- | ---: | ---: | ---: | ---: |
| `break_depressurization` | 300 s | 120 s | 1.23e-5 | 4.48e-5 |
| `natural_circulation` | 430 s | 430 s | 2.08e-5 | 4.89e-5 |
| `circulator_trip` | 300 s | 300 s | 2.86e-6 | 3.00e-5 |

순환기 트립 검산에서 저유량은 3.96초에 검출됐고 스크램은 4.46초에 발생했다.
파단의 기본 종료 시각 300초는 설정값이다. 연장 시도는 약 339초까지 전진한 기록이 있으나 판정까지 완료한 구간은 표의 120초다.
자연순환 600초 연장 시도는 구간당 수용 스텝을 650개로 제한한 조건에서 약 481.7초에 종료됐다.

### 실행

```text
python main.py --transient transient_cases --condition circulator_trip --assumptions config/assumptions/mhtgr350_literature_estimates.yaml --calibration config/calibration/s0_pressure_loss_K.yaml
python scripts/run_transient_cases.py break_depressurization natural_circulation circulator_trip --assumptions config/assumptions/mhtgr350_literature_estimates.yaml
```

첫 명령은 단일 조건을 실행해 `output/results/<시나리오>_<조건>_{states,outputs}.csv`와 `_meta.json`을 저장한다.
두 번째 명령은 지정한 세 조건만 실행해 `output/transient_cases/`에 결과와 `summary.json`, `summary.md`를 저장한다.
배치에서 `--assumptions`를 생략하면 회귀시험용 합성 입력을 사용한다. `--sensitivity`는 출력 변화 사례의 시간 간격·배관 격자 비교를 추가한다.
`meta.json`에는 활성 모델, 단순화(`model_assumptions`), 제외(`exclusions`), 단열 열구조체와 근거, 입력 파일 해시·지문·[가정]·보정,
정상→과도 보정값, 사건 발생 시각, 구간 통계, 보존 오차, 범위 검사, 판정, 검증 상태가 들어간다.

### 과도 시나리오 형식

`config/scenarios/transient_cases.yaml`을 참고한다. 과도 조건은 S0 초기조건을 이어받고 평가 한계는 조건별로 지정한다.

| 키 | 뜻 |
| --- | --- |
| `initial_condition` | 정상 초기화 조건 (`steady_state/system_loop`). K 보정 지문·기준 조건도 이것 |
| `overrides` | S0 조건 위에 깊게 덮어쓸 모델 선택·경계 신호 |
| `end_time_s` | 종료 시각 |
| `events` | 지정 시각 또는 출력 임계값으로 발생하는 사건. `delay_s`와 `required`를 선택할 수 있다 |
| `acceptance` | 해당 조건의 온도 등 계산량 상한 |
| `conservation_acceptance` | 해당 조건의 최대 상대 수지 오차 한계 |
| `solution.transient` | `rtol, atol, dt_initial_s, max_step_s, max_order, max_steps, newton_rtol/atol, jacobian_reuse`. 조건별 `transient_solution`으로 덮어쓴다 |

신호 형식(`system/signals.py`)은 상수, `step`, `ramp`, `table`(linear/step/loglog), `exponential`이다.
기울기가 꺾이는 시각(breakpoint)마다 적분을 끊고 다시 시작한다.
사건 동작 이름(`builder.actions`)은 `main_circulator.trip`, `core.power.scram`, `slsv.open`, `slsv.close`이다.
체크 밸브가 아닌 밸브는 `<밸브>.open/close`를 쓴다.

### 모델별 요약

| 항목 | 모듈 | 선택 키 (조건) | 주요 입력 (출처 / 상태) |
| --- | --- | --- | --- |
| 점동특성·지발중성자 6군·외부 반응도 | `physics/neutronics.py`, `models/core/power.py` | `reactor.power_mode: fission_plus_decay`, `fission_source: point_kinetics`, `kinetics_core_state`, `external_reactivity` | β 0.0065/0.005 [원문 PSID], Keepin U-235 6군 [문헌], Λ **null** [미확보] |
| 온도 피드백 (연료·감속재·반사체) | 같음 | `feedback_excluded` | PSID 계수 [원문·계산 근사], 대표온도 = 출력 가중 컴팩트·블록, 체적 가중 반사체 |
| 정상 임계 초기화 | 같음 | — | 정상해 대표온도를 기준온도로 (ρ_fb = 0), ρ_ext(0) = 0 요구 |
| 스크램 | 같음 | 사건 `core.power.scram` | 반응도 9 %Δρ [원문 PSID 15장 가정], 삽입 시간 **null** |
| 핵분열·붕괴열 분리 | 같음 | `specified_total` ↔ `fission_plus_decay`, `decay_source: groups/external_history`, `fission_fraction`, `decay_heat_scale`, `operating_history` | PSID Table 4.2-15 비음 최소제곱 맞춤. 후보 11군 중 양의 계수 8군 사용 (최대 약 2.5 %), 10 s 미만 외삽 |
| 순환기 성능곡선·관성 | `models/compressor/compressor.py` | `circulator.boundary_type: prescribed_mass_flow/speed/inertia`, `heat_model: cubic_similarity/shaft_power`, `drive_signal`, `speed_signal` | 정격 효율 0.805 [계산], 곡선 c0–c2·토크 b0–b2·관성 **null** (M09) |
| 밸브 (체크·차단·제어) | `models/valve/valve.py` | `mlsv: open/check_valve`, SCS `slsv_demand` | MLSV·SLSV 수치 **null** |
| 릴리프 밸브 | `models/boundary/boundary.py` | `relief_valve` | 설정압 7.18 MPa [원문 참고값], 면적·대역 입력 |
| RCCS-1 공기 루프 | `models/rccs/rccs.py` | `rccs.model_level: RCCS-0/RCCS-1`, `ambient_temperature_K` | R23 패널 형상 [원문], 굴뚝 높이 **null** (상충), 패널 열용량 **null** |
| SCS 분기 (순환기·SLSV·SCHE) | `models/heat_exchanger/water_cooler.py`, builder 다중 포트 | `domain.nodes`에 400·410·420, `shutdown_cooling_operating`, `scs.helium_flow_kg_s`, `water_*` | UA = R19 설계점 LMTD [계산], D_h·고도·유량 지수 **null** |
| 파단 감압 | `models/boundary/boundary.py` | `break: {node, z_m, area_m2, discharge_coefficient, back_pressure_Pa}` | 면적 81.7 cm² [원문 PSID], Cd 입력 |
| 물 유입 | `system/composition.py` | `water_ingress: {node, mass_flow_kg_s, temperature_K, composition, reaction}` | 성분 물성 JANAF 근사 [대조 필요], H-451 LH 원문 계수·반응 질량 근사 |
| 경계조건·제어기 | `models/boundary`, `system/control.py` | 신호, PI 제어기 | — |
| 우회 유량 보정 | `models/core/fluid.py` | `bypass_model: calibrated_parallel` (↔ `type_I_fixed_fraction` 비교) | 정상에서 11 %로 K_cal 보정 → 과도에 전달·메타 저장 |
| 고체 물성 | `physics/heat_transfer/solid_properties.py` | `solid_properties_mode: temperature_fluence`, `fluence_n_m2` | 컴팩트 ρ·cp R1 TRISO 혼합 [계산], 조사량 맵 참가자 한정 → 영역 대표값 |
| 출력 분포 | `models/core/power.py` | `operation.reactor.power_distribution` | 균일 [가정] (builder가 기록), 고온 유로 첨두계수 |
| 연료 최고온도 위치 | `models/core/solid.py` 출력 | — | 컴팩트 평균(`T_fuel`)과 중심(`T_compact_center`) 분리, TRISO 모델 없음 |
| 열구조체 | `models/heat_structure` | `heat_structure_treatment: {HS-xx: model / adiabatic + reason + basis}` | HS-11·HS-13 자료 있음, HS-09·HS-10 미확보 두께는 공학 추정 파일로 채움 (M05) |
| 다절점 RPV | 같음 | `rpv_model: multi_radial`, `rpv_radial_nodes` | 단일 노드와 비교 가능 |
| 정체 공간·재고량 | `models/plenum/stagnant.py`, builder | `stagnant_volumes: state`, `pressure_closure.type: inventory` | 보존 재고 = 유로 + 정체 공간, 비교 전용 재고는 상태 없는 정체 공간 |
| 유체 관성 | `system/inertia.py` | `fluid_inertia: true` | 독립 루프마다 루프 유량 상태 |
| 격자 세분 | builder | `grid_refinement: 2` | 배관 셀 수 배수 (노심·SG 축셀 고정) |

#### SG 축약 모델 (SG-R)

이번 구현에서는 헬륨 관군 cross flow 상관식을 제외한다.
헬륨에서 전열관으로의 열전달은 지정 관벽 온도와 유효 열전달계수를 사용하는 축약 모델로 계산한다.
SG 2차측 물·증기 유동과 상변화는 계산 범위에 포함하지 않는다.

- Q_i = h_eff,i A_i (T_He,i − T_wall,i(z, t)), h_eff = h_ref (|ṁ|/ṁ_ref)^n. 관벽 온도는 고도·시간 함수 경계다.
- He가 잃은 열 = 외부 경계로 간 열 (관벽 축열 없음). 관벽 축열은 `wall_mode: computed`에서만 둔다.
- h_ref는 He 측 유효 계수다. SG-0의 He–물 총괄 U를 이름만 바꿔 쓰지 않는다 (기준 온도·유량 지수가 다름).
- 정상 시스템에서 He 출구 528.15 K로 h_ref를 보정하고 과도에 고정한다. HeatExchanger는 2차측 객체 없이 조립된다 (`external_boundary=True`).

### 수치 처리

- **정상→과도**: 정상 시스템의 보정 미지수(SG-0 U, SG-R h_ref, 순환기 speed0·drive_torque0, 반응도 기준온도, 우회 K_cal)를
  `builder.steady_parameters`가 모아 과도 시스템에 고정값으로 넘긴다. 과도 residual에서 정상 열·수력 상태를 다시 확인한다. 유한 운전 이력의 붕괴열 군은 일치 초기 변화율을 구한다.
  사건 실행기(`steady_then_transient`)도 같은 보정값을 쓴다.
- **재시작**: 신호 꺾임점·사건마다 미분 상태(저장 열·질량·회전 속도·개도·선행핵)를 유지하고, 직전 도함수를 초기 추정값으로 대수 상태와 변화율을 다시 푼다.
  불연속 직후 큰 첫 residual에서 Newton이 느슨하게 멈추지 않도록 직전 해에서 다시 시작해 절대 기준을 맞춘다.
- **조건 사건**: 수용 스텝에서 교차를 찾고, 직전 수용점에서 선형 보간 교차 시각까지 다시 적분한 뒤 지연(delay_s) 후 적용한다.
- **희소 Jacobian 패턴**: 초기점과 상태 척도 × 1e-3으로 흔든 일반점의 유한차분 패턴 합집합을 쓴다.
  초기 추정의 균일 엔탈피에서 ∂(에너지)/∂ṁ = 0이 되어 빠지던 항을 잡는다. 장치 블록 전체를 채우는 구조 패턴
  (`SystemAssembly.block_sparsity`)은 노심 287개 상태 블록이 꽉 차 S0 폐루프에서 색 수가 19 → 380으로 늘어 쓰지 않는다.
  유량 자유 과도에는 모든 유량을 0으로 둔 점도 표본에 넣어 순·역류 방향의 스텐실을 포함한다.
  파단·릴리프·체크밸브는 초기 상태에서 비활성인 압력·엔탈피 의존성을 선언한다.
  정격의 5 % 이하에서 Newton 실패가 나면 직전 수용 상태를 표본에 더해 갱신된 패턴으로 같은 스텝을 재시도한다.
  재탐색은 수용 스텝 25개 간격으로 제한하며 builder가 구조 패턴을 지정하면 그 패턴을 사용한다.
- **수정 Newton (Jacobian 재사용)**: 반복 행렬 LU를 cj 변화 ±40 % 이내에서 재사용하고 DASSL 보정 계수 2/(1 + cj/cj_G)를 곱한다.
  재사용 및 갱신 보정이 실패하면 새 행렬을 쓰는 감쇠 Newton으로 같은 간격을 한 번 더 시도한다.
  유효하지 않은 시도 상태는 수치 실패로 처리해 간격을 줄이고 재시도한다.
  `solution.transient.jacobian_reuse: false`로 재사용을 끌 수 있다.
- **정상 밸브·제어기 식**: 정상 시스템은 평형식 x − x_t = 0을 쓴다. ẏ = 0에서 tanh 포화로 Jacobian 행이 0이 되는 것을 막는다.
- **유체 관성**: 면 유량을 모두 미분 상태로 두면 저마하수 질량식이 미분 상태끼리를 묶어 지수 2가 된다.
  그래서 계통 그래프의 독립 루프 수만큼만 루프 유량을 미분 상태로 둔다 (`system/inertia.py`).

### 과도 확장 계약

Component에 선택 메서드를 더했다. 기존 메서드와 residual 계약은 바뀌지 않는다.

| 메서드·속성 | 쓰는 곳 | 뜻 |
| --- | --- | --- |
| `steady_parameters(y, context) -> dict` | builder `steady_parameters` | 정상 시스템의 보정 미지수·기준값을 과도 시스템에 넘긴다 |
| `event_actions() -> {이름: f(t)}` | 과도 실행기 사건 | 사건 동작 (`trip`, `scram`, `open`, `close`). 반환값은 새 꺾임 시각 |
| `breakpoints()` / `breakpoints` | 과도 실행기 | 기울기가 끊기는 시각. 이 시각에서 적분을 끊고 일치 초기화로 다시 시작 |
| `inertia_loops` (Piping·노심 유체) | `system/inertia.py` | 루프 유량 상태 (키, 부호) — 면 운동량식에 (l/A) Σ 부호·q̇ |
| `SystemAssembly.trial_hooks` / `bind(t, y)` | 물 유입 혼합 물성 | 시도 상태를 provider에 결합 (전역 조성) |
| `HeliumProperties.composition_rate(p, h, ydot, context)` (선택) | 플레넘·배관·노심 질량식 | 전역 조성 변화의 밀도 변화 Σ ∂ρ/∂w ẇ |
| `StateSignal.at(t, y, context)` | 제어기 출력 → 구동기 | 구동기 신호가 상태(제어기 출력)를 읽는다 |

정상 조건 설정은 기준압(`p_sys − p0`) 또는 재고량(`M_total − M_target`, `pressure_closure.type: inventory`) 중 하나다.
보존 재고는 유로 체적 + 상태 정체 공간(`stagnant_volumes: state`)이고, 상태 없는 정체 공간 추정은 비교 전용으로 따로 적는다.

### 보존·범위·판정

- 보존 (`validation/conservation.py`): builder가 등록한 에너지 원천(노심 출력, 축동력, SG·RCCS·SCHE·열구조체 경계 제거,
  경계·파단·주입 엔탈피, 정체 공간 벽 열), 질량 원천(경계, 파단, 주입, 반응 탄소), 고체 축열(∫C dT)로 전역 수지를 계산한다.
  물 유입이면 성분 수지도 계산한다.
- 범위 검사 (`validation/range_checks.py`): He p·T, 흑연 c_p·k 표 온도, 노심 Re(층류 구간은 정보), 순환기 속도 비,
  RCCS-1 공기 온도, 붕괴열 맞춤 시간(정보), 반응도 < β, 혼합 기체 희박 한계.
- 판정에는 조건별 온도 최대값, 전 이력의 질량·에너지·성분 최대 수지 오차, 물성 적용 범위와 필수 사건의 발생을 사용한다.
  기본 상대 수지 한계는 질량 1e-4, 에너지 1e-3, 성분 1e-3이다. 성분 수지는 조성 모델을 사용할 때 적용한다.

### 이번 구현에서 제외한 것

| 제외 | 이유·대체 |
| --- | --- |
| 대체 상태방정식 (실기체 He EOS) | R1 이상기체만. 6.4 MPa·250–1000 °C에서 압축인자 ≈ 1.00–1.01 (참고) |
| 다중 상관식 선택 | McEligot(He 대류)·Churchill(마찰)만. 관군 cross flow 상관식 제외 (SG-R) |
| 해법 대체 (pseudo-transient 등) | 희소 Newton·DASSL을 사용하며 감쇠 보정과 시간 간격 재시도를 지원한다 |
| SG 2차측 물·증기 유동·상변화 | SG-0 일정 온도 물 / SG-R 관벽 온도 경계 |
| 국부 조성 차이 (물 유입) | 전역 균일 조성 근사 |
| 공기 침입 (파단 역류) | 파단 유량은 방출만 |
| 재안착 히스테리시스 (릴리프) | 개방 대역으로 매끄럽게 닫힘 |

### 미확보 입력 (실행 전 MissingInputsError로 보고)

| 입력 | 파일·키 | 쓰는 모델 |
| --- | --- | --- |
| 중성자 생성시간 Λ | operation `reactor.kinetics.generation_time_s` | 점동특성 |
| 제어봉 삽입 시간 | operation `reactor.kinetics.scram.insertion_time_s` | 스크램 |
| 순환기 성능곡선 c0–c2, 토크 곡선 b0–b2, 회전자 관성 | operation `compressor.*`, geometry `compressor.rotational_inertia_kg_m2` | 순환기 speed·inertia (M09) |
| MLSV·SLSV 밸브 수치 | geometry `flow_network.nodes.mc_inlet_mlsv.valve`, `scs.nodes.slsv.valve` | 밸브 |
| SCS 분기 고도·D_h, SCHE 유량 지수 | geometry `junctions.J20/J23.z_*`, `scs.nodes.*`, `scs.sche.flow_exponent` | SCS |
| RCCS-1 굴뚝 높이, 패널 열용량 | geometry `rccs.rccs1.*` | RCCS-1 |
| SG-R 관벽 온도 분포, 유량 지수 | operation `boundaries.sg_reduced.*` | SG-R |
| HS-09 층 두께·면적, HS-10 층 두께, 플레넘 대류 계수, SG 공동 경계 | geometry `heat_structure_models.*` | 열구조체 |
| 흑연–증기 반응 속도 계수 | 시나리오 `water_ingress.reaction.*` | 물 유입 반응 |
| 블록별 조사량 (Ex. 2c) | 시나리오 `fluence_n_m2` | 온도·조사량 물성 |

### 문헌 추정 입력 적용 (2026-12-01)

위 표의 기준 config는 원설계 미확보 상태를 `null`로 보존한다.
[문헌 추정 파일](../config/assumptions/mhtgr350_literature_estimates.yaml)을 `--assumptions`로 주면
누락된 수치만 채우고 파일 경로·키·값을 실행 결과에 기록한다. `meta.evidence`에는 항목별 문헌·URL·범위·가정이 있다.
기존 합성 입력과 값이 다르므로 두 파일을 함께 적용하지 않는다. S0 압력손실 보정 파일은 그대로 적용할 수 있다.

| 항목 | 적용값·해석 |
| --- | --- |
| 점동특성 | Λ=6.5e-4 s, 기계적 삽입 10 s. 유사 HTGR 추정이며 트립 지연은 사건 설정에 따로 둔다 |
| 주순환기 | I=95 kg·m², c=(1.45, 0.10, **+0.55**), b=(0.40, 1.20, -0.60). 코드의 `-c2` 규약으로 부호 변환 |
| 밸브 | MLSV/SLSV 행정 5 s. 폐쇄 K=280/10000을 현재 식의 누설 면적비로 환산. MLSV 기존 면적과 J18의 열림 손실 배분 유지 |
| SCS | 하부 플레넘 중심 z=1.48535 m를 더해 J20=0.73535, J23=-1.51465 m. SCHE D_h=0.025 m, 지수 0.60. 실제 노즐 도면 검증 필요 |
| RCCS | 비가열 길이 39.51 m를 집중 부력식 유효 높이로 근사. 현재 가열 길이 19.2 m를 유지하므로 C_panel=4.62684e7 J/K로 길이 환산 |
| SG-R | He→관벽 지수 0.63, 예열·비등·과열 범위를 가정한 T(z). 냉단 관벽은 출구 목표 528.15 K보다 낮게 둠. 구간 경계 고도는 측정값이 아님 |
| 열구조체 | 하부 헤드는 코드 HS-09, 상부는 HS-10. 하부 반구 면적 67.4 m² 가정, 플레넘 h=100–140 W/(m²·K). 기존 헤드 두께 0.133 m 유지 |
| SG 공동 | 고정 313.15 K, h=7.5 W/(m²·K), 방사율 0.8/0.9. 현재 S0의 명시적 외면 단열 지령이 우선하며, 이 지령을 제거한 조건에서 새 경계를 사용 |

첨부에 없는 네 층 두께도 추가 공학 추정으로 채운다. 기존 합성 시험 값을 후보로 삼아 현재 면적·재료 물성으로
열저항·질량·열용량의 규모를 점검하고 채택했다. `meta.evidence.structure_layer_thicknesses`에 개별 추정임을 기록한다.

| 층 | 추정 두께 | 민감도 검토 범위 | 700 K에서 면적당 열저항 | 추정 질량 |
| --- | --- | --- | --- | --- |
| HS-09 세라믹 타일 | 50 mm | 25–100 mm | 0.0902 m²K/W | 1.82 t |
| HS-09 MCSS 열적 등가판 | 50 mm | 25–100 mm | 0.00281 m²K/W | 10.83 t |
| HS-10 UPTPS 섬유 단열층 | 100 mm | 50–200 mm | 1.063 m²K/W | 0.431 t |
| HS-10 UPTPS 보호·지지 등가판 | 20 mm | 10–40 mm | 0.00112 m²K/W | 5.26 t |

두께는 문헌·도면에서 확보한 값이 아닌 공학 추정이다. 민감도 범위는 대표값의 0.5–2배이며 통계적 신뢰구간이 아니다.
열저항은 `R''=t/k(700 K)`, 질량은 `rho*A*t`로 계산했다. 세라믹·섬유 단열층이 금속판보다 큰 열저항을 갖고,
층 두께 합계는 해당 노드의 축방향 형상 범위보다 작다. MCSS·UPTPS의 판은 열저항·축열용 등가 평판이며
리브·지지기둥·층간 접촉저항을 별도로 재현하지 않는다. 하중·좌굴·응력에 대한 구조 설계값으로 해석하지 않는다.
`feature_matrix`는 HS-09·HS-10을 `model`로 선택해 이 추정값으로 계산한다.
SG-R의 관벽 계산 모드에 필요한 열용량·외부 컨덕턴스, 블록별 조사량 원본 맵도 추가 자료가 필요하다.
플레넘의 상수 h는 강제대류 대표값으로, 사고 자연대류를 검증한 계수가 아니다.
RCCS의 13.86 m 출처 형상과 현재 R23 형상을 서로 같은 설계판으로 간주하지 않는다.

물 유입 시나리오의 합성 반응식은 H-451 Langmuir–Hinshelwood 식으로 바꿨다.
원문 [DOE-HTGR-88111 Rev.0 §4.3.2.1, Table 4.3-1](https://digital.library.unt.edu/ark:/67531/metadc708244/m2/1/high_res_d/714896.pdf)의
SI 계수 k=(900, 110, 30), Ea=(274000, 74660, 95850) J/mol, n=0.75, R=8.314를 적용한다.
원문 음수 E_j는 코드의 `exp(-Ea_j/RT)` 양수 Ea로 저장한다.
속도는 흑연 질량분율/s이므로 가열 연료블록 흑연 웹의 기하 체적×1740 kg/m³를 곱하고 탄소 몰질량으로 나눠 mol/s로 바꾼다.
수소 억제항과 증기 포화항을 포함하며 기존 power-law 형식도 지원한다.
Fb=Fc=1, 반응 질량 고정, 균일 조성·대표 흑연 온도는 추가 모델 가정이다.
흑연 소모, 반응물 확산 제한, 고온·고분압에서의 BLH 보정은 포함하지 않으므로 장시간·고전환율 예측에 적용하지 않는다.
[ORNL/TM-2018/1057](https://info.ornl.gov/sites/publications/Files/Pub119320.pdf)은 고전 LH 식의 적용 한계를 설명한다.

`feature_matrix`의 대표 조사량은 H-451 3e25, 영구반사체 2020 1e23 n/m² (E>0.18 MeV)로 기록한다.
이는 블록별 맵이 아닌 영역별 가정값이다. H-451 k(T)의 고온 외삽은 경험식 유효 상한 1800 K에서 제한한다.

문헌·공학 추정 파일은 46개 입력을 채운다. `power_change`, `circulator_trip`, `natural_circulation`, `valve_cycle`,
`scs_start`, `break_depressurization`, `water_ingress`, `feature_matrix`의 필수 입력 검사와 정상 조립의 식·미지수 수 일치를 확인했다.
아래는 문헌 추정 입력을 처음 적용했을 때의 기록이다. 우선 세 조건의 후속 기록은 [우선 검토 사례](#우선-검토-사례)에 있다.
네 층 두께 추정 추가 전에는 Git에서 관리하는 자동시험과 새 시험을 분할 실행해 **377 passed, 1 skipped**를 확인했다.
두께 추정 추가 후 관련 시험은 **17 passed**다. 입력 누락 보고, 정격점 부호, 밸브 폐쇄 손실 환산, 고도·열용량 환산,
LH SI 속도·수소 억제·질량/열 원천, 공동 경계 조립과 H-451 고온 제한을 검사한다.

| 계산 | 계산 시간 | 상대 질량 오차 최댓값 | 상대 에너지 오차(끝) | 수치 판정 |
| --- | --- | --- | --- | --- |
| 반응도 변화 | 20 s | 3.53e-9 | 4.65e-4 | PASS |
| 순환기 트립 | 20 s | 9.12e-7 | 3.70e-4 | PASS; 저유량 스크램 약 4.46 s |
| 물 유입·H-451 LH | 90 s | 1.16e-5 | 1.61e-5 | PASS |
| SG-R·RCCS-1·SG 공동·조사량 물성 | 1 s | 3.52e-16 | 9.89e-8 | PASS; **HS-09/10은 두께 미확보로 단열 처리한 부분 구성** |
| 네 층 공학 추정 추가 후 `feature_matrix` | 20 s | 5.28e-16 | 4.34e-7 | PASS; **HS-09·HS-10을 모델링**, 원래 벤치마크의 하부 경계 단열은 유지 |

마지막 행은 별도의 조건 덮어쓰기 없이 문헌·공학 추정 파일로 실행했다. 여덟 대표 사례 모두 필수 입력 누락이 없으며,
네 층 두께는 원문값이 아니라 공학 추정으로 결과의 `assumptions`에 기록된다.

### 미해결 사항

| 항목 | 현상 | 다음 단계 |
| --- | --- | --- |
| 장시간 저유량 구간 | 파단과 자연순환을 연장하면 작은 스텝이 반복된다. 조건별 검산 시간은 [우선 검토 사례](#우선-검토-사례)에 있다 | 장시간 냉각 구간의 수렴 및 허용오차·격자 민감도 확인 |
| 물 유입 질량 오차의 시간 간격 의존 | 국부 질량식의 연쇄법칙형 ρ_w ẇ 항이 Δw² 오차를 쌓는다. 주입 사례에는 최대 스텝 1 s를 사용한다 | 보존형 질량 상태의 도입 검토 |
| SCS 기동 | 트립 300 s 후 SLSV를 열고 10 s 뒤 60 s 유량 램프를 적용한다. 지정 유량의 SCS 모델로 600 s 계산을 통과했다 | 장치 성능 자료와 열제거 시계열 비교 |

## Word·Excel 관리

Word·Excel 문서, 생성 이력 JSON, 내부 검토 자료, 문서 생성·검수 도구와 문서 전용 검사는 로컬 PC에서 관리한다.
파일은 기존 경로에 보관하고 `.gitignore`로 Git 추적에서 제외한다. 제외된 파일을 강제로 추가하지 않는다.

저장소에는 이 안내와 입력 안내 Markdown, 변수·방정식 기준 CSV를 유지한다.
수치 감사 도구 `scripts/audit_s0.py`와 계산 코드의 자동검사는 계속 Git에서 관리한다.
문서 작업용 패키지와 생성·검수 절차는 로컬 문서 작업 환경에서 별도로 관리한다.


## 사건·판정과 초기화 규칙

조건 사건은 매 수용 스텝에서 검사하고, 교차 시각을 보간해 직전 수용점에서 다시 적분한 뒤 처리한다.
지연 사건은 발생 시각순으로 처리한다. 종료 시각을 포함해 같은 시각에 연쇄 발동하는 보호 사건을 확인한다.
입력이 불연속이면 직전 구간은 좌극한까지 적분하고, 사건과 새 입력을 적용한 대수 상태를 다시 계산한다.
교차 시각의 정확도는 계산 간격과 허용오차의 영향을 받는다.
판정과 범위 검사는 수용 계산점 및 불연속 시각 양쪽을 사용한다.
알 수 없는 판정 항목과 유한하지 않은 한계값은 실행 전에 거부한다.

유한 운전 이력의 붕괴열 군에는 일치 초기 변화율을 구한다.
흑연–증기 반응 흡열은 연료 컴팩트가 아닌 흑연 블록에 배분하고,
현열 에너지 수지에서 화학에너지로 전달된 열을 별도 항으로 기록한다.
등온 정체 공간의 벽 열량에는 조성 변화에 따른 엔탈피·밀도 변화 항을 포함한다.

물 유입 성분 수지는 좌극한 유량으로 적분한 진단값을 기록하고 판정에 반영한다.
가압·감압 냉각의 RPV 참고 한계는 각각 698.15 K와 803.15 K이며, 1873.15 K를 컴팩트 중심온도 검산 한계로 적용한다.
한계의 출처는 [ANL MHTGR 사고 모델 평가](https://publications.anl.gov/anlpubs/2007/08/59659.pdf#page=30)다.
조건별 `comparison`은 참고값으로 보고한다. 독립 실험 비교가 구현될 때까지 자동 `data_validated` 판정은 false다.

## 변수·방정식 기준표

`docs/variable_registry.csv`는 기준 설계의 개념 변수와 실제 코드 상태의 대응을 관리한다.
`registry_required=yes`는 해당 모델을 선택할 때 등록되는 독립 상태, `conditional`은 모드에 따라
상태 또는 경계가 되는 항목, `no`는 유도값·입력·별칭·진단 또는 계산 범위 밖 항목이다.
정상에서만 등록하는 보정 미지수는 과도에 매개변수로 전달하며 중복 상태로 등록하지 않는다.
`runtime_name_pattern`의 `{fluid}`, `{pipe}`, `{plenum}`, `{circulator}`, `{valve}`, `{controller}` 등은
`code_reference`에 적힌 장치 종류의 인스턴스 이름이다. `{port}`는 `helium_inlet`, `helium_outlet`,
`helium_ports[i]`, `port`이며, `[i]`·`[i,j]`와 `{k}`는 0부터 시작하는 인덱스다.
노심 `{region}`은 평균·고온 유로와 반사체·배럴, `{temperature}`는 `T_fuel`, `T_block`, `T`에 대응한다.

`docs/equation_registry.csv`에는 코드의 residual ID 패턴, 식, 미지수·의존성, 식 개수와 residual 척도를 적는다.
접속·장치마다 패턴의 개수를 적용하며, 정상 압력/재고 폐합은 기존 질량식 한 개를 교체한다.
`derived.*`, `diagnostic.*`와 `0 independent` 항목은 열원·결합·보존 진단이며 DAE 식 개수에 더하지 않는다.
상태 척도와 residual 척도는 서로 다르다. 유한 운전 이력의 붕괴열 초기값은 평형값 1로 강제하지 않는다.

동기화 검사는 34개 정상·과도 구성에서 상태 이름 254개와 residual ID 652개를 대조했다.
SG-R 관벽 지정/축열, 순환기 속도/관성, SCS, RCCS-1, 릴리프, 물 유입, PI 제어, 루프 관성을 포함하며,
상태별 단위·종류와 중복 대응 여부, 미지수 수와 식 수의 일치를 확인했다.
이 검사는 코드와 표의 대응 검사이며 입력자료·실험 비교 검증 상태는 각 행에서 별도로 표시한다.
