# Added

## English

- `galerkin`: **`galerkin.laminated_plate`, laminated plates and thermal bending.** `solve_laminated_plate` bends and stretches stacks of isotropic or orthotropic plies at any angle (extension–bending coupling included) under pressure, point forces and a temperature change through and across the plate, with in-plane supports and held points; `laminate_stiffness` gives A, B, D and A_s. The Mindlin plate's locking-free element plus P2 in-plane displacement. Validated against a printed laminate stiffness example, exact cross-ply Navier fields for span/thickness 10 to 1000, free-plate thermal bending and stored scikit-fem values; very thin plates miss registered rounding bounds, the symmetric cross-ply centre deflection misses its bound at the finest mesh, and a clamped plate under an in-plane temperature gradient misses the scikit-fem bound at n = 64, as stated in the document. [Laminated plates and thermal bending](docs/packages/galerkin/laminated_plate.md).

## 한국어

- `galerkin`: **적층 판과 열 굽힘 `galerkin.laminated_plate`.** `solve_laminated_plate`는 임의 각도의 등방·직교 이방 층 적층(신장–굽힘 결합 포함)을 압력, 집중하중, 두께·평면 방향 온도 변화 아래 굽히고 늘이며, 면내 지지와 점 고정을 받습니다. `laminate_stiffness`는 A, B, D, A_s를 줍니다. Mindlin 판의 잠김 없는 요소에 P2 면내 변위를 더했습니다. 인쇄된 적층 강성 예제, 폭/두께 10–1000의 정확 직교 적층 Navier 장, 자유 판 열 굽힘, 저장한 scikit-fem 값으로 검증했고, 아주 얇은 판의 반올림 한계, 가장 고운 메시에서 대칭 직교 적층의 중심 처짐 한계, 평면 온도 기울기를 받는 clamped 판의 n = 64 scikit-fem 한계에 못 미치는 것은 문서에 적었습니다. [적층 판과 열 굽힘](packages/galerkin/laminated_plate.md).
