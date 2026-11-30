# 과도 모델과 표준 경로 (담당 5, 2026-11-30)

S0 정상상태 위에 과도 해석 모델을 붙였다. 모든 모델은 시나리오 조건에서 고르고, 같은 표준 경로를 따른다:
builder → 정상 초기화 → 과도 계로 이전 → 사건·꺾임점마다 재시작 적분 → 보존·범위 판정 → 결과 파일.

- **코드 완성**: 아래 모델은 모두 표준 경로에서 조립·계산된다 (`tests/transient`, 대표 사례).
- **자료 검증**: 아직 아니다. 미확보 입력이 많아 대표 사례는 시험 전용 합성 값(`config/assumptions/test_only_transient_inputs.yaml`)으로 돌렸다.
  결과 메타데이터의 `verification_status`가 이 둘을 나눠 적는다.

## 1. 실행

```bash
# 과도 사례 한 개 (정상 초기화 포함)
python main.py --transient transient_cases --condition power_change \
  --assumptions config/assumptions/test_only_transient_inputs.yaml \
  --calibration config/calibration/s0_pressure_loss_K.yaml
# 대표 사례 전체 + dt·격자 민감도
python scripts/run_transient_cases.py --sensitivity
```

결과: `output/results/<시나리오>_<조건>_{states,outputs}.csv`, `_meta.json`.
`meta.json`에는 활성 모델, 단순화(`model_assumptions`), 제외(`exclusions`), 단열 열구조체와 근거, 입력 파일 해시·지문·[가정]·보정,
정상→과도 보정값, 사건 발생 시각, 구간 통계, 보존 오차, 범위 검사, 판정, 검증 상태가 들어간다.

## 2. 과도 시나리오 형식

`config/scenarios/transient_cases.yaml` 참고. 과도 조건은 S0 조건을 이어받는다.

| 키 | 뜻 |
| --- | --- |
| `initial_condition` | 정상 초기화 조건 (`steady_state/system_loop`). K 보정 지문·기준 조건도 이것 |
| `overrides` | S0 조건 위에 깊게 덮어쓸 모델 선택·경계 신호 |
| `end_time_s` | 종료 시각 |
| `events` | `{name, action, time_s}` 또는 `{name, action, trigger: {output, below/above}, delay_s}` |
| `solution.transient` | `rtol, atol, dt_initial_s, max_step_s, max_order, newton_rtol/atol, jacobian_reuse` |

신호 형식(`system/signals.py`): 상수, `step`, `ramp`, `table`(linear/step/loglog), `exponential`.
꺾이는 시각(breakpoint)마다 적분을 끊고 다시 시작한다.

사건 동작 이름 (`builder.actions`): `main_circulator.trip`, `core.power.scram`, `slsv.open`, `slsv.close`
(밸브는 체크 밸브가 아니면 `<밸브>.open/close`).

## 3. 모델별 요약

| 항목 | 모듈 | 선택 키 (조건) | 주요 입력 (출처 / 상태) |
| --- | --- | --- | --- |
| 점동특성·지발중성자 6군·외부 반응도 | `physics/neutronics.py`, `models/core/power.py` | `reactor.power_mode: fission_plus_decay`, `fission_source: point_kinetics`, `kinetics_core_state`, `external_reactivity` | β 0.0065/0.005 [원문 PSID], Keepin U-235 6군 [문헌], Λ **null** [미확보] |
| 온도 피드백 (연료·감속재·반사체) | 같음 | `feedback_excluded` | PSID 계수 [원문·계산 근사], 대표온도 = 출력 가중 컴팩트·블록, 체적 가중 반사체 |
| 정상 임계 초기화 | 같음 | — | 정상해 대표온도를 기준온도로 (ρ_fb = 0), ρ_ext(0) = 0 요구 |
| 스크램 | 같음 | 사건 `core.power.scram` | 반응도 9 %Δρ [원문 PSID 15장 가정], 삽입 시간 **null** |
| 핵분열·붕괴열 분리 | 같음 | `specified_total` ↔ `fission_plus_decay`, `decay_source: groups/external_history`, `fission_fraction`, `decay_heat_scale`, `operating_history` | PSID Table 4.2-15 11군 맞춤 (최대 2.5 %), 10 s 미만 외삽 |
| 순환기 성능곡선·관성 | `models/compressor/compressor.py` | `circulator.boundary_type: prescribed_mass_flow/speed/inertia`, `heat_model: cubic_similarity/shaft_power`, `drive_signal`, `speed_signal` | 정격 효율 0.805 [계산], 곡선 c0–c2·토크 b0–b2·관성 **null** (M09) |
| 밸브 (체크·차단·제어) | `models/valve/valve.py` | `mlsv: open/check_valve`, SCS `slsv_demand` | MLSV·SLSV 수치 **null** |
| 릴리프 밸브 | `models/boundary/boundary.py` | `relief_valve` | 설정압 7.18 MPa [원문 참고값], 면적·대역 입력 |
| RCCS-1 공기 루프 | `models/rccs/rccs.py` | `rccs.model_level: RCCS-0/RCCS-1`, `ambient_temperature_K` | R23 패널 형상 [원문], 굴뚝 높이 **null** (상충), 패널 열용량 **null** |
| SCS 분기 (순환기·SLSV·SCHE) | `models/heat_exchanger/water_cooler.py`, builder 다중 포트 | `domain.nodes`에 400·410·420, `scs.helium_flow_kg_s`, `water_*` | UA = R19 설계점 LMTD [계산], D_h·고도·유량 지수 **null** |
| 파단 감압 | `models/boundary/boundary.py` | `break: {node, z_m, area_m2, discharge_coefficient, back_pressure_Pa}` | 면적 81.7 cm² [원문 PSID], Cd 입력 |
| 물 유입 | `system/composition.py` | `water_ingress: {node, mass_flow_kg_s, temperature_K, composition, reaction}` | 성분 물성 JANAF 근사 [대조 필요], 반응 속도 **null** |
| 경계조건·제어기 | `models/boundary`, `system/control.py` | 신호, PI 제어기 | — |
| 우회 유량 보정 | `models/core/fluid.py` | `bypass_model: calibrated_parallel` (↔ `type_I_fixed_fraction` 비교) | 정상에서 11 %로 K_cal 보정 → 과도에 전달·메타 저장 |
| 고체 물성 | `physics/heat_transfer/solid_properties.py` | `solid_properties_mode: temperature_fluence`, `fluence_n_m2` | 컴팩트 ρ·cp R1 TRISO 혼합 [계산], 조사량 맵 참가자 한정 → 영역 대표값 |
| 출력 분포 | `models/core/power.py` | `operation.reactor.power_distribution` | 균일 [가정] (builder가 기록), 고온 유로 첨두계수 |
| 연료 최고온도 위치 | `models/core/solid.py` 출력 | — | 컴팩트 평균(`T_fuel`)과 중심(`T_compact_center`) 분리, TRISO 모델 없음 |
| 열구조체 | `models/heat_structure` | `heat_structure_treatment: {HS-xx: model / adiabatic + reason + basis}` | HS-11·HS-13 자료 있음, HS-09·HS-10 두께 **null** (M05) |
| 다절점 RPV | 같음 | `rpv_model: multi_radial`, `rpv_radial_nodes` | 단일 노드와 비교 가능 |
| 정체 공간·재고량 | `models/plenum/stagnant.py`, builder | `stagnant_volumes: state`, `pressure_closure.type: inventory` | 보존 재고 = 유로 + 정체 공간, 비교 전용 재고는 상태 없는 정체 공간 |
| 유체 관성 | `system/inertia.py` | `fluid_inertia: true` | 독립 루프마다 루프 유량 상태 |
| 격자 세분 | builder | `grid_refinement: 2` | 배관 셀 수 배수 (노심·SG 축셀 고정) |

### SG 축약 모델 (SG-R)

이번 구현에서는 헬륨 관군 cross flow 상관식을 제외한다.
헬륨에서 전열관으로의 열전달은 지정 관벽 온도와 유효 열전달계수를 사용하는 축약 모델로 계산한다.
SG 2차측 물·증기 유동과 상변화는 계산 범위에 포함하지 않는다.

- Q_i = h_eff,i A_i (T_He,i − T_wall,i(z, t)), h_eff = h_ref (|ṁ|/ṁ_ref)^n. 관벽 온도는 고도·시간 함수 경계다.
- He가 잃은 열 = 외부 경계로 간 열 (관벽 축열 없음). 관벽 축열은 `wall_mode: computed`에서만 둔다.
- h_ref는 He 측 유효 계수다. SG-0의 He–물 총괄 U를 이름만 바꿔 쓰지 않는다 (기준 온도·유량 지수가 다름).
- 정상 계에서 He 출구 528.15 K로 h_ref를 보정하고 과도에 고정한다. HeatExchanger는 2차측 객체 없이 조립된다.

## 4. 수치 처리

- **정상→과도**: 정상 계의 보정 미지수(SG-0 U, SG-R h_ref, 순환기 speed0·drive_torque0, 반응도 기준온도, 우회 K_cal)를
  `builder.steady_parameters`가 모아 과도 계에 고정값으로 넘긴다. 과도 잔차에 ẏ = 0을 넣어 다시 확인한다.
- **재시작**: 신호 꺾임점·사건마다 미분 상태(저장 열·질량·회전 속도·개도·선행핵)를 유지하고, 대수 상태와 변화율을 일치 초기화로 다시 푼다.
  불연속 직후 큰 첫 잔차에서 Newton이 느슨하게 멈추지 않도록 직전 해에서 다시 시작해 절대 기준을 맞춘다.
- **조건 사건**: 수용 스텝에서 교차를 찾고, 직전 수용점에서 선형 보간 교차 시각까지 다시 적분한 뒤 지연(delay_s) 후 적용.
- **희소 Jacobian 패턴**: 초기점과, 상태 척도 × 1e-3으로 흔든 일반점의 합집합.
  초기 추정의 균일 엔탈피에서 ∂(에너지)/∂ṁ = 0이 되어 빠지던 항을 잡는다.
- **수정 Newton (Jacobian 재사용)**: 반복 행렬 LU를 cj 변화 ±40 % 이내에서 재사용하고 DASSL 보정 계수 2/(1 + cj/cj_G)를 곱한다.
  수렴이 느리면 갱신한다. 대표 사례에서 약 5배 빠르다. `solution.transient.jacobian_reuse: false`로 끌 수 있다.
- **정상 밸브·제어기 식**: 정상 계는 평형식 x − x_t = 0을 쓴다. ẏ = 0에서 tanh 포화로 Jacobian 행이 0이 되는 것을 막는다.
- **유체 관성**: 면 유량을 모두 미분 상태로 두면 저마하수 질량식이 미분 상태끼리를 묶어 지수 2가 된다.
  그래서 계통 그래프의 독립 루프 수만큼만 루프 유량을 미분 상태로 둔다 (`system/inertia.py`).

## 5. 보존·범위·판정

- 보존 (`validation/conservation.py`): builder가 등록한 에너지 원천(노심 출력, 축동력, SG·RCCS·SCHE·열구조체 경계 제거,
  경계·파단·주입 엔탈피, 정체 공간 벽 열), 질량 원천(경계, 파단, 주입, 반응 탄소), 고체 축열(∫C dT)로 전역 수지를 계산한다.
  물 유입이면 성분 수지도 계산한다.
- 범위 검사 (`validation/range_checks.py`): He p·T, 흑연 c_p·k 표 온도, 노심 Re(층류 구간은 정보), 순환기 속도 비,
  RCCS-1 공기 온도, 붕괴열 맞춤 시간(정보), 반응도 < β, 혼합 기체 희박 한계.
- 판정: acceptance(시간 최대값) + 보존(질량 1e-4, 에너지 끝 1e-3) + 범위(위반 없음).

## 6. 이번 구현에서 제외한 것 (문서화)

| 제외 | 이유·대체 |
| --- | --- |
| 대체 상태방정식 (실기체 He EOS) | R1 이상기체만. 6.4 MPa·250–1000 °C에서 압축인자 ≈ 1.00–1.01 (참고) |
| 다중 상관식 선택 | McEligot(He 대류)·Churchill(마찰)만. 관군 cross flow 상관식 제외 (SG-R) |
| 해법 대체 (pseudo-transient, Newton 실패 시 다른 해법) | 희소 Newton·DASSL만. 실패하면 원인·위치를 적고 멈춘다 |
| SG 2차측 물·증기 유동·상변화 | SG-0 일정 온도 물 / SG-R 관벽 온도 경계 |
| 국부 조성 차이 (물 유입) | 전역 균일 조성 근사 |
| 공기 침입 (파단 역류) | 파단 유량은 방출만 |
| 재안착 히스테리시스 (릴리프) | 개방 대역으로 매끄럽게 닫힘 |

## 7. 미확보 입력 (실행 전 MissingInputsError로 보고)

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

## 8. 미해결 사항 (2026-11-30)

| 항목 | 현상 | 다음 단계 |
| --- | --- | --- |
| 장시간 저유량 구간 수치 정체 | 파단 사례 약 321 s(p ≈ 0.9 MPa, 주 유량 < 1 kg/s)부터 스텝이 1e-2 s로 줄고 수정 Newton이 반복 실패. 자연순환·SCS 기동도 수백 s 이후 같은 양상. 대표 사례는 300 s까지로 줄였다 | 매끄러운 상류 가중·|ṁ| 근사의 ε(현재 공칭 유량 × 1e-4)과 저유량 열전달 천이의 기울기를 점검, 저유량 전용 스텝 제어 |
| 물 유입 질량 오차의 시간 간격 의존 | 국부 질량식의 연쇄법칙형 ρ_w ẇ 항이 ρ ∝ 1/R_mix 곡률로 Δw² 오차를 쌓는다 (최대 스텝 20 s에서 2.6e-4 → 1 s에서 1.2e-5) | 보존형 질량 상태(체적별 M) 도입 또는 주입 중 스텝 제한 유지 |
| 변수표 반영 | 새 상태·식(예: `core.power.n`, `inertia.q*`, `*.x`, `primary.w_*`)이 `docs/variable_registry.csv`에 없다 | 역할별 registry patch |
| SCS 실제 기동 시각 | S1b는 트립 후 5–7.5 min 기동인데 대표 사례는 정체 문제로 60 s에 기동 | 정체 해결 후 원래 시각으로 |
