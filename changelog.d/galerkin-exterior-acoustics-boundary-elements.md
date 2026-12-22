# Added

## English

- `galerkin`: **3D sound radiation and scattering in unbounded space from a closed surface mesh alone.** `galerkin.acoustics3d_boundary.solve_acoustic_exterior_3d` solves the Burton–Miller equation with P1 Galerkin boundary elements and a dense matrix, for given surface velocities and an incident plane wave. It returns the surface pressure, the pressure at points in the fluid, the far-field amplitude and the radiated power, which is integrated over the far field so that it holds at low frequency. A problem over `memory_limit` (4 GiB by default, about 16,000 nodes) is refused before its matrix is allocated. A positive `outward_normal_velocity` leaves the fluid, so an expanding body has a negative one. It warns about coarse meshes, narrow gaps and thin parts. All registered criteria are met:
  - pulsating, oscillating and rigid spheres at ka = 1, 3 and 8 converge at orders 1.91 to 2.00;
  - at the interior resonances of the meshes themselves, where the uncombined equation is off by 27 % to 630 %, the error equals that of the neighbouring frequencies;
  - the power of a translating sphere is within 1.7 % of the closed form from ka = 1e-3 to 3;
  - surface pressures agree with Bempp-cl 0.4.2 on the same mesh to 4.8e-6.

  [Exterior 3D acoustics](docs/packages/galerkin/acoustics3d_boundary.md).

## 한국어

- `galerkin`: **닫힌 표면 메시만으로 무한 공간의 3D 소리 방사와 산란을 풉니다.** `galerkin.acoustics3d_boundary.solve_acoustic_exterior_3d`는 표면 속도와 입사 평면파를 받아 Burton–Miller 식을 P1 갈레르킨 경계요소와 밀집 행렬로 풉니다. 표면 음압, 유체 안 점의 음압, 원거리 진폭, 방사 파워를 돌려줍니다. 파워는 원거리장에서 적분하므로 낮은 주파수에서도 맞습니다. `memory_limit`(기본 4 GiB, 절점 약 16,000개)을 넘는 문제는 행렬 할당 전에 거부합니다. 양수 `outward_normal_velocity`는 유체를 떠나는 방향이므로 팽창하는 물체의 값은 음수입니다. 거친 메시, 좁은 틈, 얇은 부분은 경고합니다. 등록한 기준을 모두 충족했습니다:
  - 맥동 구, 진동 구, 강체 구는 ka = 1, 3, 8에서 차수 1.91–2.00으로 수렴합니다;
  - 메시 자체의 내부 공진에서 결합하지 않은 식은 27–630 % 틀리지만, 이 풀이기의 오차는 이웃 주파수와 같습니다;
  - 병진하는 구의 파워는 ka = 1e-3–3에서 닫힌 꼴과 1.7 % 안에서 맞습니다;
  - 표면 음압은 같은 메시의 Bempp-cl 0.4.2와 4.8e-6까지 일치합니다.

  [3D 외부 음향](packages/galerkin/acoustics3d_boundary.md).
