from minilite.deck import read_deck

cards = read_deck("sfr30.inp")
print("카드", len(cards), "장")
kind, name, fields = cards[1]          # 둘째 카드: 노심 관
print("종류:", kind, " 이름:", name)
for key, val in fields.items():
    print("   ", key, "=", val)
