# Added

## English

- `em.rotating_machine2d`: **a `circuit` block** joins the windings, and solid conductors named in it, to the lumped elements of `em.transient_eddy2d`'s circuits, diodes and timed switches included, solved together with the turning machine by `galerkin.circuit_rotating_machine`. Documents without a circuit keep every byte of their results. Sectors of a machine layer that only touch are no longer refused as overlapping by rounding. [2D rotating machines](docs/packages/simcase/em_rotating_machine2d.md#circuit).

## 한국어

- `em.rotating_machine2d`: **`circuit` 블록**이 권선과, 이름을 적은 고체 도체를 `em.transient_eddy2d` 회로의 집중 소자(다이오드와 시각이 정해진 스위치 포함)와 잇고, `galerkin.circuit_rotating_machine`이 도는 기계와 함께 풉니다. 회로가 없는 문서의 결과는 바이트까지 그대로입니다. 기계 층의 맞닿기만 한 섹터를 반올림 때문에 겹친다고 거부하던 일도 없어졌습니다. [2D 회전기](packages/simcase/em_rotating_machine2d.md#회로).
