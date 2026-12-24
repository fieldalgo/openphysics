# Added

## English

- `mechanics.laminate_damage2d`: a held side may turn, `"held": {"bottom": {"x": "0 mm", "y": "0 mm"}}`. A strip sheared between such sides breaks at its strength, where clamped grips started damage 8 % too early. `first_damage.at_grip` now also speaks when damage starts in the second row of triangles beside a grip. [Keys](docs/packages/simcase/mechanics_laminate_damage2d.md#keys).

## 한국어

- `mechanics.laminate_damage2d`: 고정한 변이 돌 수 있습니다. `"held": {"bottom": {"x": "0 mm", "y": "0 mm"}}`로 씁니다. 그런 변 사이에서 전단한 띠는 강도에서 끊어집니다. 물림 사이에서는 손상이 8 % 일찍 시작했습니다. 이제 `first_damage.at_grip`은 물림 옆 둘째 줄의 삼각형에서 손상이 시작해도 알립니다. [키](packages/simcase/mechanics_laminate_damage2d.md#키).
