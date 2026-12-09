# Added

## English

- `simcase`: **driven 3D guide documents, `em.driven3d`.** A format 0.3 document with one `3d` component meshed by `mesh.element_size` names its rectangular TE10 ports and absorbing faces by boundary name and gets the port scattering matrix from `galerkin.maxwell3d` (exp(-i omega t), element order 1 or 2), with the driven field of each port when fields are saved. Port shape, band and vacuum refusals name the document's boundary. [Driven guide documents](docs/packages/simcase/em_driven3d.md).

## 한국어

- `simcase`: **구동 3D 도파관 문서 `em.driven3d`.** `mesh.element_size`로 메싱하는 `3d` 구성 요소 하나를 둔 형식 0.3 문서가 직사각형 TE10 포트와 흡수 면을 경계 이름으로 적으면, `galerkin.maxwell3d`(exp(-i omega t), 요소 차수 1 또는 2)로 포트 산란 행렬을 얻고 장을 저장하면 포트마다 구동한 장도 얻습니다. 포트 모양·대역·진공 거부는 문서의 경계 이름을 밝힙니다. [구동 도파관 문서](packages/simcase/em_driven3d.md).
