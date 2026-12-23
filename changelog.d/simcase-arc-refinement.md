# Fixed

## English

- `simcase`: **an arc refined by `mesh.controls` follows its circle.** On region documents the arcs of a circle that another curve cuts, and those of a path (fillets), stayed the 16-sided polygon of the coarse `mesh.element_size` when a distance grading, `mesh.grading` or a region's `element_size` refined the mesh there. The stress or flux at the polygon's corners then grew with every refinement: the peak of a semicircular edge notch reached 4.65 S at 0.0125 mm for 3.06 S, that of a rounded shoulder 2.85 S for 1.94 S, the effective index of a stadium core was 0.006 low, and the tip deflection of the Turek–Hron FSI1 benchmark on a coarse document mesh 8.6 % low (now 4.2 %). Results of documents that refine such an arc change; whole circles, and documents without a smaller size on an arc, keep their meshes. [The meshine hand-off](docs/packages/simcase/geometry_engine.md#the-meshine-hand-off).

## 한국어

- `simcase`: **`mesh.controls`로 곱게 한 호가 원을 따라갑니다.** 영역 문서에서 다른 곡선이 자른 원의 호와 경로의 호(필렛)는, 거리에 따른 크기나 `mesh.grading`, 영역의 `element_size`로 그곳의 메시를 곱게 해도 성긴 `mesh.element_size`의 16각형으로 남았습니다. 그래서 다각형 모서리의 응력이나 열유속이 곱게 할수록 커졌습니다. 반원 가장자리 노치의 최대 응력은 0.0125 mm에서 3.06 S 대신 4.65 S, 둥근 어깨는 1.94 S 대신 2.85 S였고, 스타디움 코어의 유효 굴절률은 0.006 낮았으며, 성긴 문서 메시의 Turek–Hron FSI1 끝 처짐은 8.6 % 낮았습니다(지금은 4.2 %). 그런 호를 곱게 하는 문서의 결과가 바뀝니다. 온전한 원과, 호에 더 작은 크기가 걸리지 않는 문서의 메시는 그대로입니다. [meshine으로 넘기기](packages/simcase/geometry_engine.md#meshine-넘기기).
