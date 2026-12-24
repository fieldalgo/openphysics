# Added

## English

- `simcase`: **`piezoelectric.static3d` takes `element_order: 2`.** Ten-node tetrahedra do not lock in bending: a PZT-4 bimorph on 0.5 mm elements deflects 6.84 µm, where linear tetrahedra give 4.50 µm. The default stays 1 and its results are unchanged. `galerkin.solve_piezoelectric_3d` takes the ids of edge nodes for supports and electrodes at order 2. [Element order](docs/packages/simcase/piezoelectric_static3d.md#element-order).

## 한국어

- `simcase`: **`piezoelectric.static3d`가 `element_order: 2`를 받습니다.** 10절점 사면체는 굽힘에서 잠기지 않습니다. 0.5 mm 요소의 PZT-4 바이모프가 6.84 µm 휘며, 선형 사면체는 4.50 µm를 줍니다. 기본값은 1 그대로이고 그 결과는 바뀌지 않습니다. `galerkin.solve_piezoelectric_3d`는 차수 2에서 지지와 전극에 변 절점의 번호도 받습니다. [요소 차수](packages/simcase/piezoelectric_static3d.md#요소-차수).
