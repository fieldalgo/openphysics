# Fixed

## English

- `simcase`: **`piezoelectric.static3d` says when its linear tetrahedra are too stiff.** The shipped bimorph, 2 elements through its thickness, bent 0.61 of the beam formula, and nothing in the run said so. It now reports `W-P1-LOCKING` at `mesh.element_size`; use `element_order: 2` or at least 8 elements through a thickness that bends. A layer bonded to a soft plate is reported too, although nearly all of its energy is an even strain, and so is a strip that turns sideways instead of only stretching. No result changes. [What was measured](docs/packages/simcase/piezoelectric_static3d.md#limits).

## 한국어

- `simcase`: **`piezoelectric.static3d`가 선형 사면체가 지나치게 뻣뻣할 때 알립니다.** 두께에 요소가 2개인 배포 예제 바이모프는 보 공식의 0.61배만 휘는데 실행은 아무 말이 없었습니다. 이제 `mesh.element_size` 경로에서 `W-P1-LOCKING`을 냅니다. `element_order: 2`를 쓰거나 굽는 두께에 요소를 8개 이상 두십시오. 에너지가 거의 모두 고른 변형인, 연한 판에 붙인 층도, 늘어나기만 하지 않고 옆으로 돌아가는 띠도 알립니다. 결과는 바뀌지 않습니다. [잰 값](packages/simcase/piezoelectric_static3d.md#한계).
