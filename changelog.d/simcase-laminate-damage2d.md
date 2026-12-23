# Added

## English

- `simcase`: **Experimental: a laminate pulled until it breaks, as a document.** `mechanics.laminate_damage2d` takes a flat laminate with any outline and holes and moves one side; the result has the largest force, the first damage and the path after it. A mesh too coarse for the fracture energies is refused with the largest element size that fits. Against tests the engine with 10 teeth was 5 to 10 % too high with a 2 mm hole, 16 to 29 % with 6 mm and 27 to 28 % with 10 mm; with enough teeth about 20 % with 2 mm; and every result says so. A run counts the cracks side by side and warns when a split seems locked in the mesh. Two examples `laminate_damage_*`. [Laminate damage](docs/packages/simcase/mechanics_laminate_damage2d.md).

## 한국어

- `simcase`: **실험 단계: 적층판을 부서질 때까지 당기는 문서.** `mechanics.laminate_damage2d`는 윤곽이 자유롭고 구멍이 있어도 되는 평평한 적층판의 한 변을 움직이고, 최대 힘, 첫 손상, 그 뒤의 경로를 냅니다. 파괴 에너지에 비해 메시가 거칠면 거절하고 맞는 가장 큰 요소 크기를 알려 줍니다. 시험과 비교하면 엔진은 톱니 10개로 2 mm 구멍에서 5~10 %, 6 mm에서 16~29 %, 10 mm에서 27~28 % 높았고, 톱니가 충분하면 2 mm에서도 약 20 % 높으며, 모든 결과에 이를 적습니다. 실행마다 나란한 균열 수를 세고, 갈라짐이 메시에 잠긴 듯하면 경고합니다. 예제는 `laminate_damage_*` 둘입니다. [적층판 손상](packages/simcase/mechanics_laminate_damage2d.md).
