# Fixed

## English

- `simcase`: **`em.driven3d`, and `em.cavity3d` meshed by `mesh.element_size`, refuse `mesh.minimum_angle` and `mesh.grading`.** They took both and used neither, so a mesh meant to be finer somewhere was not. Refine with `mesh.controls`. [Driven 3D fields](docs/packages/simcase/em_driven3d.md), [cavities](docs/packages/simcase/cavity3d.md).

## 한국어

- `simcase`: **`em.driven3d`와 `mesh.element_size`로 메시하는 `em.cavity3d`가 `mesh.minimum_angle`과 `mesh.grading`을 거부합니다.** 전에는 둘을 받고 쓰지 않아, 어딘가를 촘촘히 하려던 메시가 그대로였습니다. `mesh.controls`로 촘촘히 하십시오. [3D 구동 전자기장](packages/simcase/em_driven3d.md), [공진기](packages/simcase/cavity3d.md).
