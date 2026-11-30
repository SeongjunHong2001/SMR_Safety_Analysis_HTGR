"""입력 덱 읽기 — 한 줄에 카드 하나: 종류 이름 키=값 ..."""


def value(text):
    """'3.5' → 3.5, '355:510' → (355.0, 510.0), 그 밖은 글자."""
    try:
        if ":" in text:
            return tuple(float(x) for x in text.split(":"))
        return float(text)
    except ValueError:
        return text


def read_deck(path):
    """입력 덱 → [(종류, 이름, {키: 값}), ...]. '*' 줄은 주석."""
    cards = []
    for line in open(path, encoding="utf-8"):
        words = line.split("#")[0].split()
        if not words or words[0].startswith("*"):
            continue
        fields = dict(w.split("=") for w in words[2:])
        fields = {k: value(v) for k, v in fields.items()}
        cards.append((words[0], words[1], fields))
    return cards
