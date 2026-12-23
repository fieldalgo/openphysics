# Added

## English

- `em.transient_eddy3d`: **a `circuit` block** joins the stranded solenoids and the solid conductors to the lumped elements of `em.transient_eddy2d`'s circuits, diodes and timed switches included, solved together with the field by `galerkin.circuit_eddy_current3d`. Materials are linear. Documents without a circuit keep every byte of their results. [3D transient eddy currents](docs/packages/simcase/em_transient_eddy3d.md#circuit).

## 한국어

- `em.transient_eddy3d`: **`circuit` 블록**이 다발 솔레노이드와 고체 도체를 `em.transient_eddy2d` 회로의 집중 소자(다이오드와 시각이 정해진 스위치 포함)와 잇고, `galerkin.circuit_eddy_current3d`가 자기장과 함께 풉니다. 재료는 선형입니다. 회로가 없는 문서의 결과는 바이트까지 그대로입니다. [3D 과도 와전류](packages/simcase/em_transient_eddy3d.md#회로).
