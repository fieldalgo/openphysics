# Fixed

## English

- `simcase`: **`mechanics.hyperelasticity3d` says when its linear tetrahedra are too stiff.** At `element_order` 1, its default, a bent or nearly incompressible part could deflect a tenth of the true amount without a word. The run now reports `W-P1-LOCKING` at `mesh.element_size`; use `element_order: 2`. No result changes. [What it judges](docs/packages/simcase/mechanics_hyperelasticity3d.md#run).

## 한국어

- `simcase`: **`mechanics.hyperelasticity3d`가 선형 사면체가 지나치게 뻣뻣할 때 알립니다.** 기본인 `element_order` 1에서 굽거나 거의 비압축성인 부품은 참값의 10분의 1만 처지면서도 아무 말이 없었습니다. 이제 `mesh.element_size` 경로에서 `W-P1-LOCKING`을 냅니다. `element_order: 2`를 쓰십시오. 결과는 바뀌지 않습니다. [무엇을 판단하는가](packages/simcase/mechanics_hyperelasticity3d.md#실행).
