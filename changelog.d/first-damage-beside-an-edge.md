# Added

## English

- `simcase`: **`mechanics.laminate_damage2d` now warns when its first damage comes earlier at a hole, a notch or the end of a grip than the force it reports.** The stress is that of whole triangles, so the force came out half the time more than 24 % too high, without a word at grips and notches. `W-EDGE-STRESS` names the force that the stress at the edge gives, from the same solve: 176 N for the 247 N of `laminate_damage_open_hole`, where a mesh three times as fine gives 180 N. No result changes, but `--strict` stops on it. [The first damage beside an edge](docs/packages/simcase/mechanics_laminate_damage2d.md#the-first-damage-beside-an-edge).

## 한국어

- `simcase`: **`mechanics.laminate_damage2d`가, 첫 손상이 보고한 힘보다 구멍이나 홈, 물린 변의 끝에서 먼저 생기면 이제 경고합니다.** 응력을 삼각형 전체에서 보므로 절반에서는 힘이 24 % 넘게 높게 나왔고, 물린 변과 홈에서는 아무 말이 없었습니다. `W-EDGE-STRESS`가 같은 풀이에서 변의 응력이 주는 힘을 어림해 말합니다. `laminate_damage_open_hole`의 247 N은 176 N이라고 하며, 세 배 촘촘한 메시는 180 N을 줍니다. 결과는 바뀌지 않지만 `--strict`는 이 경고에서 멈춥니다. [변 옆의 첫 손상](packages/simcase/mechanics_laminate_damage2d.md#변-옆의-첫-손상).
