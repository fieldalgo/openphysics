# Added

## English

- `galerkin.frame3d`: **3D frames of straight Timoshenko beams and truss bars.** It solves linear statics, natural frequencies (consistent mass with rotary and torsional inertia) and linear buckling.
  - The beam is the exact homogeneous Timoshenko solution: nodally exact for nodal and uniform member loads, and free of shear locking.
  - Sections: rectangle, circle, tube, I and general, each documented with which torsion constant and shear factor is exact or approximate.
  - Loads and supports: end releases, held and prescribed components, nodal forces and moments, uniform line loads, and temperature changes and gradients.
  - Outputs: section forces along each member, reactions, fibre stress, and the torsional share of each mode.
  - Validated against closed forms with shear, a three-hinged portal, an independent matrix solution, rotation invariance, Timoshenko frequency equations, Euler and Engesser buckling, pure torsional buckling and a 3D solid.
  - One registered gate is not met: S9, Euler–Bernoulli at L/h = 1000, which differs by the shear term the element keeps.
  - Not included: lateral–torsional buckling, warping and shear-centre offsets.

  [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- `galerkin.frame3d`: **직선 Timoshenko 보와 트러스 부재로 된 3D 골조.** 선형 정해석, 고유진동수(회전·비틀림 관성을 포함한 일관 질량), 선형 좌굴을 풉니다.
  - 보 요소는 Timoshenko 방정식의 정확한 동차해입니다. 절점 하중과 균일 부재 하중에 대해 절점에서 정확하고 전단 잠김이 없습니다.
  - 단면: 직사각형, 원, 관, I, 일반. 비틀림 상수와 전단 계수가 정확한지 근사인지 단면마다 문서에 적었습니다.
  - 하중과 지지: 끝단 해제, 고정·지정 성분, 절점 힘과 모멘트, 균일 선 하중, 온도 변화와 기울기.
  - 출력: 부재를 따른 단면력, 반력, 섬유 응력, 모드마다 비틀림의 몫.
  - 전단을 포함한 닫힌 해, 3힌지 문형 골조, 독립 행렬 해, 회전 불변성, Timoshenko 진동수 방정식, Euler·Engesser 좌굴, 순수 비틀림 좌굴, 3D 고체로 검증했습니다.
  - 등록 기준 하나는 미충족입니다: S9(L/h = 1000에서 Euler–Bernoulli와 비교)는 요소가 남기는 전단 항만큼 다릅니다.
  - 넣지 않은 것: 횡-비틀림 좌굴, 뒤틀림, 전단 중심 편심.

  [3D 골조](packages/galerkin/frame3d.md).
