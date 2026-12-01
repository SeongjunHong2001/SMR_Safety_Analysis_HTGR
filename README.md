# HAMSTER · HTGR

MHTGR-350의 헬륨 유동과 고체 온도 변화를 계산하는 프로그램이다.
초기 운전조건에서 정상상태를 구한 뒤, 지정된 입력 변화나 장치 사건에 대한 온도·압력·유량 응답을 계산한다.

## 실행해 보기

Python 3.10 이상이 필요하다. 프로젝트 최상위 폴더에서 실행한다. 패키지 설치와 실행에는 같은 Python 환경을 사용한다.

### GitHub Codespaces (Linux)

Codespace에서 저장소를 연 뒤 **Terminal → New Terminal**로 터미널을 열고, 아래 명령을 프로젝트 최상위 폴더에서 실행한다. Codespaces의 Python 3 환경을 사용하며, 별도의 `apt` 패키지는 필요하지 않다.

```bash
python3 --version
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python main.py
```

`python3 --version`이 3.10 이상인지 확인한다. 의존성 설치가 끝나면 `python main.py`가 HAMSTER 메뉴를 연다. 새 터미널을 열 때는 프로젝트 폴더에서 `source .venv/bin/activate`를 다시 실행한 다음 앱을 실행한다. 메뉴에서 **[1] 시나리오 폴더에서 선택·실행**을 고를 수 있다. 명령줄 실행 옵션은 아래 예시와 `python main.py --help`를 참고한다.

가상환경 생성 시 `venv` 모듈이 없다는 오류가 나면 Linux 배포판의 Python 가상환경 패키지(예: Debian/Ubuntu의 `python3-venv`)를 설치한 뒤 `python3 -m venv .venv`부터 다시 실행한다.

```text
python -m pip install -r requirements.txt
python main.py
```

Windows에서는 `run_hamster.cmd`를 더블클릭해도 된다.

1. 주 메뉴의 **[1] 시나리오 폴더에서 선택·실행**에서 파일을 고른다. `flow_table_linear.yaml`은 400~420초에 지정 유량을 157.1 kg/s에서 141.39 kg/s로 줄이는 예제다.
2. 조건이 여러 개면 계산 조건을 선택한다. 보정 파일 적용을 물으면 같은 초기 운전조건에 대한 파일인지 확인한다.
3. 계산 후 결과 메뉴의 **[3] 그래프 그리기**를 선택한다. `연료 온도`, `압력`처럼 보고 싶은 항목을 검색하고 표시된 번호를 고른다. 저장된 시간 범위 안에서 원하는 구간을 입력한다. 단위가 다른 항목의 추세를 비교하려면 **0–1 정규화**, 점 없이 표시하려면 **선만 그리기**를 선택한다.

이전 결과는 주 메뉴의 **[3] 저장된 결과 보기·그래프**에서 다시 연다.
계산을 중단하려면 `Ctrl+C`를 누른다. 터미널 실행은 중단한 경우에도 실행 기록과 로그를 남긴다.

## 입력과 결과의 위치

시나리오는 `config/scenarios/`의 YAML 파일이다. 목록에는 파일명이 표시되며 새 파일을 추가하면 목록을 다시 열 때 반영된다.
메뉴와 `--scenario`의 적분 진행 로그 간격은 `config/simulation.yaml`의 `progress_logging.every_steps`에서 설정한다.

결과는 `output/results/`에 저장한다. 메뉴에서 실행하면 매번 별도 폴더에 CSV·판정 JSON·`run.log`를 남긴다.
파일이 생성된 경우에도 결과 메뉴의 판정과 검사 수행 여부를 확인한다.

메뉴 없이 실행하려면 다음과 같이 지정한다. 같은 결과 폴더로 다시 실행하면 같은 이름의 파일을 덮어쓴다.

```text
python main.py --scenario flow_table_linear.yaml --calibration config/calibration/s0_pressure_loss_K.yaml --output-dir output/results/flow_reduction
```

실행 옵션은 `python main.py --help`로 확인한다. 코드 시험은 `python -m pytest -q`로 실행한다.

## 우선 검토 사례

| 검토 대상 | `transient_cases.yaml` 조건 | 기본 종료 시각 | 출력 감소 시작 |
| --- | --- | ---: | --- |
| 감압 전도냉각(DCC) 초기 응답 | `break_depressurization` | 300초 | 2초 |
| 가압 전도냉각(PCC) 초기 응답 | `natural_circulation` | 430초 | 1초 |
| 강제유량 감소·상실(LOFC) 응답 | `circulator_trip` | 300초 | 순환기 유량 125 kg/s 미만 검출 후 0.5초 |

노심에는 지정 총열출력 이력을 사용한다. 제어봉 삽입·인출 효과는 각각 출력 감소·증가로 입력한다.
정지 후 잔열도 같은 이력에 포함한다. 중성자 동특성과 물·공기 유입은 프로젝트 범위에서 제외한다.

`circulator_trip`은 순환기 트립 후 관성 감속으로 유량을 계산한다. 지정 유량 감소를 확인할 때는 `flow_table_linear.yaml`을 사용한다.

```text
python main.py --transient transient_cases --condition circulator_trip --assumptions config/assumptions/mhtgr350_literature_estimates.yaml --calibration config/calibration/s0_pressure_loss_K.yaml
```

다른 우선 사례는 `--condition` 값을 바꿔 선택한다. 장치 사건 과도는 CLI에서 실행하고 저장 결과는 메뉴에서 조회할 수 있다.
문헌·공학 추정값의 출처와 가정은 추정 파일의 `meta.evidence`에 있다. 적용한 값은 결과의 `assumptions`에 기록된다.
`test_only_transient_inputs.yaml`은 코드 회귀시험 전용이다. 한 실행에는 추정 파일 또는 시험 파일 중 하나를 선택한다.

세 사례는 정상조건의 SG-0과 고정 온도 RCCS-0 경계를 사용한다. 지정 출력 이력을 적용한 과도 계산과 장시간 저유량 수렴 확인이 남아 있다.
사고 응답은 DCC의 압력·파단 유량, PCC의 주루프 유량, LOFC의 보호 사건 시각과 총열출력 시계열에서 확인한다.
출력 이력의 가정과 계산 범위는 [모델·개발·검증 안내](docs/model.md#우선-검토-사례)를 참고한다.

## 상세 안내

- [입력과 시나리오 작성](docs/config_schema.md)에서 초기조건, 풀이 설정, 결과 확인 방법을 찾을 수 있다.
- [모델·개발·검증 안내](docs/model.md)에서 방정식, 모델 가정, 검증 범위를 확인한다.

Word·Excel 문서, 내부 검토 자료와 문서 생성·검수 도구는 로컬 PC에서 관리하며 Git에 포함하지 않는다.
