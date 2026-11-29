# Added

## English

- `build_mesh3d` meshes general z cylinders and spheres among boxes and slab layers on the meshloom route (stage 5, slice 5; experimental). Supported layouts:
  - several cylinders;
  - rings where a layer level passes through a cylinder;
  - coaxial (nested) cylinders;
  - cylinders stacked cap to cap;
  - spheres among prisms.

  The other features work as before, with the later one winning. Curved surfaces are sampled with meshloom's public samplers, and each sampled surface is reported. `result.complex` holds the exact complex, with exact region volumes. Layouts outside the stage 5 conditions are refused by name. A prism wholly inside a cylinder, and a cylinder or sphere across the joint of two prisms of one region, are not taken yet. `thermal.steady3d` solves these components. [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#general-cylinders-and-spheres-slice-5).

## 한국어

- `build_mesh3d`가 상자와 판 층 사이의 일반 z 원통과 구를 meshloom 경로로 메시합니다(5단계 슬라이스 5, 실험 단계). 받는 배치는 다음과 같습니다.
  - 원통 여럿;
  - 층 경계가 원통을 지나는 고리;
  - 동축(포개진) 원통;
  - 뚜껑끼리 쌓은 원통;
  - 프리즘 사이의 구.

  다른 피처와는 전과 같이 나중 피처가 이깁니다. 곡면은 meshloom의 공개 표본기로 표본화하며 표본화한 곡면마다 보고합니다. `result.complex`는 정확한 영역 부피를 담은 정확한 구성입니다. 5단계 조건 밖의 배치는 이름을 밝혀 거부합니다. 원통 안에 완전히 든 프리즘, 한 영역의 두 프리즘 이음매에 걸친 원통이나 구는 아직 받지 않습니다. `thermal.steady3d`가 이런 구성 요소를 풉니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#일반-원통과-구슬라이스-5).
