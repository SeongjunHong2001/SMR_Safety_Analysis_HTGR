import textwrap

# 입력 덱을 한 줄씩 읽어 보인다. 긴 카드는 60칸에서 접는다.
for line in open("sfr30.inp", encoding="utf-8"):
    line = line.rstrip()
    if line.startswith("*"):
        continue                       # 주석 줄은 건너뛴다
    for part in textwrap.wrap(line, 60, subsequent_indent="    "):
        print(part)
