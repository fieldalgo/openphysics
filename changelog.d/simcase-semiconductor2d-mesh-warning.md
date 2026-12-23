# Added

## English

- `simcase`: **`W-DEBYE-MESH` warns when a semiconductor document's grid is coarser than the Debye length.** A semiconductor region whose largest cell spacing, along x or y, exceeds the extrinsic Debye length L_D = sqrt(eps kT / (q^2 N)) of its doping (N = |N_D - N_A|, or the largest |net| of a `doping_profile` on the region's nodes, at least 2 ni) is warned at the element size that sets the spacing, with the region, the spacing and L_D. Such a grid gave wrong currents with no diagnostic: on a symmetric abrupt silicon pn strip the anode current was off by up to 1.5 % at 1.2 L_D, 21 % at 2.4 L_D, 280 % at 12 L_D and 3700 % at 120 L_D against a 0.5 nm grid. It is a warning that `accept` acknowledges; documents still run. Studio's 2D page counts the document's warnings in its record-size estimate, which the warning's message had pushed past. The page's limits now also state that the MOS example stops before strong inversion and that ni does not follow the temperature. [Limitations](docs/packages/simcase/semiconductor2d.md#limitations).

## 한국어

- `simcase`: **반도체 문서의 격자가 Debye 길이보다 거칠면 `W-DEBYE-MESH`로 경고합니다.** x나 y 방향의 가장 큰 셀 간격이 도핑의 외인성 Debye 길이 L_D = sqrt(eps kT / (q^2 N))(N = |N_D - N_A|, 또는 영역 절점에서 본 `doping_profile`의 가장 큰 |net|, 적어도 2 ni)를 넘는 반도체 영역은, 그 간격을 정한 요소 크기에서 영역, 간격, L_D와 함께 경고됩니다. 이런 격자는 아무 진단 없이 틀린 전류를 냈습니다. 대칭 계단형 실리콘 pn 띠에서 양극 전류는 0.5 nm 격자에 비해 1.2 L_D에서 최대 1.5 %, 2.4 L_D에서 21 %, 12 L_D에서 280 %, 120 L_D에서 3700 % 어긋났습니다. `accept`로 인정할 수 있는 경고이며 문서는 그대로 실행됩니다. Studio 2D 화면의 기록 크기 추정은 이제 문서의 경고를 셉니다. 경고 메시지가 기록을 추정보다 크게 만들었기 때문입니다. 페이지의 한계에는 MOS 예제가 강한 반전 전에서 멈춘다는 것과 ni가 온도를 따르지 않는다는 것도 적었습니다. [한계](packages/simcase/semiconductor2d.md#한계).
