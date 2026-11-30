# HAMSTER · HTGR

MHTGR-350의 헬륨 유동과 고체 온도 변화를 계산하는 프로그램이다.
초기 운전조건에서 정상상태를 구한 뒤, 지정한 시각에 출력·유량을 바꿔 온도와 압력의 응답을 확인한다.

## 실행해 보기

Python 3.10 이상이 필요하다. 프로젝트 최상위 폴더에서 실행한다. 패키지 설치와 실행에는 같은 Python 환경을 사용한다.

```text
python -m pip install -r requirements.txt
python main.py
```

Windows에서는 `run_hamster.cmd`를 더블클릭해도 된다.

1. 주 메뉴의 **[1] 시나리오 폴더에서 선택·실행**에서 파일을 고른다. `power_80_percent.yaml`은 400초부터 20초 동안 출력을 350 MW에서 280 MW로 낮추고 600초까지 계산하는 예제다.
2. 조건이 여러 개면 계산 조건을 선택한다. 보정 파일 적용을 물으면 같은 초기 운전조건에 대한 파일인지 확인한다.
3. 계산 후 결과 메뉴의 **[3] 그래프 저장·열기**를 선택한다. 변수명을 검색하고 표시된 번호를 골라 그래프를 저장한다.

이전 결과는 주 메뉴의 **[3] 저장된 결과 조회·변수 검색·그래프**에서 다시 연다.
계산을 중단하려면 `Ctrl+C`를 누른다. 터미널 실행은 중단한 경우에도 실행 기록과 로그를 남긴다.

## 입력과 결과의 위치

시나리오는 `config/scenarios/`의 YAML 파일이다. 목록에는 파일명이 표시되며 새 파일을 추가하면 목록을 다시 열 때 반영된다.
진행 로그 간격은 `config/simulation.yaml`의 `progress_logging.every_steps`에서만 수정한다.

결과는 `output/results/`에 저장한다. 메뉴에서 실행하면 매번 별도 폴더에 CSV·판정 JSON·`run.log`를 남긴다.
파일이 생성된 경우에도 결과 메뉴의 판정과 검사 수행 여부를 확인한다.

메뉴 없이 실행하려면 다음과 같이 지정한다. 같은 결과 폴더로 다시 실행하면 같은 이름의 파일을 덮어쓴다.

```text
python main.py --scenario power_80_percent.yaml --output-dir output/results/my_case
```

실행 옵션은 `python main.py --help`로 확인한다. 코드 시험은 `python -m pytest -q`로 실행한다.

## 과도 사례 (코드 검증 단계)

순환기 트립·자연순환·밸브 개폐·SCS 기동·파단 감압·물 유입·반응도 변화 같은 과도 모델은
`config/scenarios/transient_cases.yaml`의 대표 사례로 실행한다.

```text
python main.py --transient transient_cases --condition power_change --assumptions config/assumptions/mhtgr350_literature_estimates.yaml --calibration config/calibration/s0_pressure_loss_K.yaml
```

기준 config의 `null`은 문헌 추정 파일로 채운다. 파일의 `meta.evidence`에 출처·URL·범위·변환식·추가 가정을 기록했다.
이는 검증된 장치 입력이 아니며 실행 결과의 `assumptions`에 남는다. MCSS·UPTPS 네 층 두께도 공학 추정값과 민감도 범위를 기록해 `feature_matrix`에 적용한다.
기존 `test_only_transient_inputs.yaml`은 코드 회귀시험 전용이며 문헌 추정 파일과 함께 적용하지 않는다.
모델·입력·제외 항목·미해결 사항은 [모델·개발·검증 안내](docs/model.md)의 과도 모델 절에 있다.

## 상세 안내

- [입력과 시나리오 작성](docs/config_schema.md): 초기조건·입력 변화·풀이 설정·오류 확인·그래프 읽기
- [모델·개발·검증 안내](docs/model.md): 계산 원리·주요 가정·개발 시 확인할 사항과 검증 범위

Word·Excel 문서, 내부 검토 자료와 문서 생성·검수 도구는 로컬 PC에서 관리하며 Git에 포함하지 않는다.
