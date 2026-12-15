# Added

## English

- `galerkin`: **`galerkin.piezoelectric3d`, 3D linear static piezoelectricity.** `solve_piezoelectric_3d` solves the coupled equilibrium and Gauss law on P1 or P2 (ten-node) tetrahedra with fully anisotropic `c^E`, `e`, `eps^S` in the mesh axes (constant or per region), electrodes at a voltage or floating (one shared potential, zero charge), non-uniform prescribed potentials, face tractions and surface charge, body force and free charge (constants or callbacks), and supports by face tag or node id. It reports displacement, potential, element strain, stress, field and flux density, electrode charges and potentials, reactions and the stored energy. Validated against pre-registered criteria: uniform and quadratic patches, `refsol.thickness_mode`, electrode bookkeeping, manufactured-solution orders, the plane-strain limit against `galerkin.piezoelectric`, and blind stored scikit-fem values; two registered cells were not met and are reported. [3D piezoelectricity](docs/packages/galerkin/piezoelectric3d.md).

## 한국어

- `galerkin`: **3D 선형 정적 압전 `galerkin.piezoelectric3d`.** `solve_piezoelectric_3d`는 P1 또는 P2(열 절점) 사면체에서 결합된 평형과 Gauss 법칙을 풉니다. 메시 축의 완전 이방성 `c^E`, `e`, `eps^S`(상수 또는 영역별), 전압 전극과 부유 전극(공유 전위 하나, 전하 0), 균일하지 않은 지정 전위, 면 견인력과 면전하, 체적력과 자유 전하(상수 또는 콜백), 면 태그나 절점 번호로 주는 지지를 받습니다. 변위, 전위, 요소 변형률·응력·전기장·전기 변위, 전극 전하와 전위, 반력, 저장 에너지를 돌려줍니다. 사전 등록한 기준으로 검증했습니다: 균일·2차 패치, `refsol.thickness_mode`, 전극 부기, 제조해 차수, `galerkin.piezoelectric`과의 평면 변형률 극한, 맹검 scikit-fem 저장값. 등록한 칸 둘은 미충족이며 보고합니다. [3D 압전](packages/galerkin/piezoelectric3d.md).
