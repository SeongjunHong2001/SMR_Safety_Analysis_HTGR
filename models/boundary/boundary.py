"""외부 급수/증기/냉각조건 시나리오.

TODO: 변수와 공간 이산화 모델을 정의한 뒤 구현한다.
"""
from interfaces.component import Component

class Boundary(Component):
    def __init__(self, config=None, properties=None):
        self.config = config or {}
        self.properties = properties

    def register(self, registry):
        raise NotImplementedError("Boundary: 변수/방정식 확정 후 등록")

    def residual(self, t, y, ydot, context):
        raise NotImplementedError("Boundary: 공간 이산화 residual 방정식 구현 필요")
