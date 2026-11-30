"""모든 실행 기록을 다시 만든다(윈도우·맥·리눅스 공통).

실행: python run_all.py
"""
import subprocess
import sys

SCRIPTS = ("s01 s02a s02b s02c s02d s02e s02f s03a s03b s03c "
           "s04a s04b s04c s04d s05a s05b s05c s06a s06b "
           "s07a s07b s07c s07d s08a s08b s08c s09a s09b s09c "
           "s10a s10b b1 b2 b3 b4 run s12a s12b s12c "
           "my_accident").split()
CASES = [("sfr30.inp", "ulof"), ("my_tau20.inp", "ulof"),
         ("my_n10.inp", "ulof")]


def save(cmd, out):
    """명령 하나를 돌려 화면 출력을 파일로 저장한다."""
    with open(out, "w", encoding="utf-8") as f:
        subprocess.run([sys.executable] + cmd, stdout=f, check=True)


for s in SCRIPTS:
    print(s)
    save([f"{s}.py"], f"outputs/{s}.txt")
for deck, name in CASES:
    stem = deck.split(".")[0]
    print(stem, name)
    out = f"outputs/case_{stem}_{name}.txt"
    save(["my_case.py", deck, name], out)
print("done")
