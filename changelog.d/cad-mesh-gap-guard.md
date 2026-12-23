# Added

## English

- Studio: **two bodies that face each other closely without touching are refused before meshing.** A gap between bodies with no contact used to be meshed as an empty cavity: no heat crosses it, and its cost grows as it narrows (a cube 0.1 mm inside an air box's cavity at h 2 mm: 368,119 tetrahedra in 113 s; at 0.05 mm the point cap). The mesh and heat routes now refuse, with `CAD_MESH_UNSUPPORTED` and `params.reason` `gap`, a pair of bodies whose outer faces face each other (outward normals within about 26° of opposite) closer than 0.1 times the smaller body size, naming the two bodies, the gap, the limit, the area and the two faces. Bodies that touch share their faces as before, and wider gaps mesh as before. The message says what to do: close the gap so that the bodies touch, or set a mesh size that fits the gap. No document of the CAD corpora is refused by it.

## 한국어

- Studio: **접촉 없이 가깝게 마주 보는 두 바디를 메시 전에 거부합니다.** 접촉이 없는 바디 사이의 틈은 빈 공동으로 메시되었습니다. 열이 건너가지 못하고, 틈이 좁을수록 비용이 커집니다(h 2 mm에서 공기 상자의 공동 안쪽으로 0.1 mm 작은 정육면체: 113초에 사면체 368,119개, 0.05 mm에서는 점 상한). 이제 메시와 열 경로는 두 바디의 바깥 면이 서로 마주 보고(바깥 법선이 반대 방향에서 약 26° 안) 더 작은 바디 크기의 0.1배보다 가까우면 `CAD_MESH_UNSUPPORTED`, `params.reason` `gap`으로 거부하고, 두 바디, 틈, 한계, 면적, 두 면을 알려 줍니다. 맞닿는 바디는 전처럼 면을 공유하고, 더 넓은 틈은 전처럼 메시됩니다. 메시지는 할 일을 알려 줍니다: 바디가 맞닿도록 틈을 닫거나, 틈에 맞는 메시 크기를 정합니다. CAD 코퍼스의 문서 중 이 검사로 거부되는 것은 없습니다.
