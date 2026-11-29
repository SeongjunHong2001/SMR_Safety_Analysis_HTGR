# minilite 참고 예제

SFR30을 대상으로 한 별도 실습 코드다. HTGR 시나리오를 실행하려면 프로젝트 최상위의 [HAMSTER 안내](../README.md)를 따른다.
이 폴더에서는 `*.inp`가 운전·모델 입력, `minilite/`가 계산 코드이며 `s*.py`와 `b*.py`는 개별 실습 예제다.

## 한 사례 실행

프로젝트 최상위 PowerShell에서 다음 명령을 실행한다. 결과를 저장할 `outputs/` 폴더를 먼저 만든다.

```powershell
cd final_project_example
python -m pip install numpy matplotlib
New-Item -ItemType Directory -Force outputs
python my_case.py sfr30.inp ulof
```

마지막 명령의 `sfr30.inp`는 입력 파일, `ulof`는 사고 선택이다. `plof`, `utop`, `ulohs`로 바꿀 수도 있다.
프로그램은 정상상태를 구한 뒤 선택한 사고를 적용해 600초까지 계산한다. 위 사례의 그래프는 `outputs/case_sfr30_ulof.png`에 저장한다.

여러 사고를 한 번에 비교하려면 같은 폴더에서 `python run.py`를 실행한다.
터미널에 최고온도 등 요약값을 표시하고 네 사고의 결과를 `outputs/scen.npz`에 저장한다.
이 예제의 입력·결과는 HAMSTER의 YAML·CSV와 별도 형식이다.
