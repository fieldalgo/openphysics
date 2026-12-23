# Added

## English

- `galerkin`: **a 3D elastic solid vibrating in an unbounded fluid, coupled in both directions, from the solid's mesh alone.** `galerkin.vibroacoustics3d_exterior.solve_vibroacoustic_exterior_3d` joins P1 or P2 tetrahedra in the solid with the boundary elements of `galerkin.acoustics3d_boundary` around it, for tractions, body forces, Rayleigh damping and an incident plane wave. It returns the displacement, the surface pressure, the sound anywhere outside, and the fed, dissipated and radiated powers. The fluid's damping is taken from the far field, so the fluid never feeds the solid: the plain coupling gave a soft undamped shell a negative fed power at its resonance. Not included: fluid in cavities, coupled modes and shell elements. [A solid vibrating in an unbounded fluid](docs/packages/galerkin/vibroacoustics3d_exterior.md).

## 한국어

- `galerkin`: **무한 유체 속에서 진동하는 3D 탄성체를 고체 메시만으로 양방향 연성해 풉니다.** `galerkin.vibroacoustics3d_exterior.solve_vibroacoustic_exterior_3d`는 고체의 P1·P2 사면체와 그 둘레의 경계요소(`galerkin.acoustics3d_boundary`)를 잇습니다. 견인력, 체적력, Rayleigh 감쇠, 입사 평면파를 받고, 변위, 표면 음압, 바깥 어디에서나의 소리, 넣은 파워와 잃은 파워와 방사 파워를 돌려줍니다. 유체의 감쇠는 원거리장에서 구하므로 유체가 고체에 에너지를 주지 않습니다. 단순 연성은 감쇠 없는 연한 껍질의 공진에서 넣은 파워가 음수였습니다. 공동 안의 유체, 연성 고유 모드, 셸 요소는 없습니다. [무한 유체 속에서 진동하는 고체](packages/galerkin/vibroacoustics3d_exterior.md).
