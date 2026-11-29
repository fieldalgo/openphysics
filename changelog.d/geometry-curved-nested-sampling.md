# Fixed

## English

- With general cylinders and spheres, the two sampled surfaces of a nested pair no longer cross when their gap is thin. The pairs are a disk in a disk, a sphere in a sphere, and a sphere in a cylinder. Both surfaces are sampled at s_p = min(h, 1.2 t) for a least gap t. Before, nested cylinders 0.01 mm apart at h 1 mm reached meshloom with crossing rings and were refused in meshloom's words (`InvalidPLC`, `RecoveryError`). The estimate is now checked before sampling. It counts an off-centre nested disk at its least gap, not at the difference of radii. prepare refuses by name any hand-off whose nested sampled surfaces could meet. The estimate now also counts the elements a fine sampled surface forces on each side (#471's transition terms at the surface's own edge size); a 7 × 7 array of small vias was estimated at 19,266 tetrahedra against 805,111 built and is now estimated at 985,651, and thin nested gaps are refused before meshing instead of after minutes of it. [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- 일반 원통과 구가 있을 때, 틈이 얇아도 포개진 쌍의 두 표본 곡면이 더는 가로지르지 않습니다. 쌍은 원판 안의 원판, 구 안의 구, 원통 안의 구입니다. 가장 좁은 틈 t에 대해 두 곡면을 s_p = min(h, 1.2 t)로 표본화합니다. 전에는 h 1 mm에서 0.01 mm 떨어져 포개진 원통이 고리가 서로 가로지른 채 meshloom에 닿았고, meshloom의 말(`InvalidPLC`, `RecoveryError`)로 거부되었습니다. 이제 표본화하기 전에 추정을 확인합니다. 중심이 어긋나 포개진 원판은 반지름 차가 아니라 가장 좁은 틈으로 셉니다. 포개진 표본 곡면이 만날 수 있는 넘겨받기는 prepare가 이름을 밝혀 거부합니다. 추정은 이제 표본 곡면이 양쪽에 만드는 요소도 셉니다(곡면 자신의 변 크기에서 #471의 전이 항). 작은 비아의 7 × 7 배열은 사면체 805,111개를 만들었는데 추정은 19,266이었고, 이제 985,651입니다. 얇은 포개진 틈은 몇 분 메시한 뒤가 아니라 메시하기 전에 거부합니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#사용).
