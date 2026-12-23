# Fixed

## English

- `simcase`: **a plate clamped all round takes its pressure on a coarse mesh.** The 3D mechanical documents refused a load as soon as one mesh triangle had all three nodes on held sides, which a corner triangle between two clamped sides has. Now only a load on faces of a support that holds that component is refused. Newly accepted: tractions and gauge pressures on a face whose neighbouring sides are held, in `mechanics.elasticity3d`, `buckling3d`, `harmonic3d`, `transient3d`, `plasticity3d`, `finite_strain_plasticity3d`, `hyperelasticity3d`, `contact3d`, `topology3d` and `piezoelectric.static3d`. Results of documents that ran before do not change. [3D elasticity](docs/packages/simcase/mechanics_elasticity3d.md).
- `simcase`: **`mechanics.explicit_dynamics3d` refuses two names on the same mesh faces.** When a traction or a contact on a selection shared faces with a traction on a side, the selection took those faces and the side's traction was lost there without a word. If you ran such a document, compute it again. [Explicit dynamics](docs/packages/simcase/mechanics_explicit3d.md).

## 한국어

- `simcase`: **사방을 고정한 판이 성긴 메시에서도 압력을 받습니다.** 3D 역학 문서는 세 절점이 모두 붙잡힌 옆면에 있는 메시 삼각형이 하나만 있어도 하중을 거부했는데, 고정한 두 옆면 사이의 모서리 삼각형이 그렇습니다. 이제 그 성분을 붙잡는 지지의 면에 준 하중만 거부합니다. 새로 받아들이는 것은 이웃한 옆면이 붙잡힌 면의 견인력과 게이지 압력이며, `mechanics.elasticity3d`, `buckling3d`, `harmonic3d`, `transient3d`, `plasticity3d`, `finite_strain_plasticity3d`, `hyperelasticity3d`, `contact3d`, `topology3d`, `piezoelectric.static3d`에서 그렇습니다. 전에 실행되던 문서의 결과는 바뀌지 않습니다. [3D 탄성](packages/simcase/mechanics_elasticity3d.md).
- `simcase`: **`mechanics.explicit_dynamics3d`가 같은 메시 면의 두 이름을 거부합니다.** 선택에 준 견인력이나 접촉이 옆면의 견인력과 면을 공유하면, 선택이 그 면을 가져가고 옆면의 견인력은 거기서 아무 말 없이 사라졌습니다. 그런 문서를 실행했다면 다시 계산하십시오. [양해법 동역학](packages/simcase/mechanics_explicit3d.md).
