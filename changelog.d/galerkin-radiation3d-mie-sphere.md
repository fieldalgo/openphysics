# Added

## English

- `galerkin`: **the radiated-field post-processing is checked against the Mie series of a perfectly conducting sphere.** A sphere with ka = 1 in a plane wave, meshed by Gmsh with an absorbing outer sphere and driven by its scattered field, meets the registered gates: pattern error 3.5e-2 and scattering cross-section error 3.2e-2 at an outer radius of 0.9 wavelength, both improving on the 0.5-wavelength boundary. The tests' Mie series agrees with stored miepython 3.4.0 (MIT) values to 1e-10; miepython is never imported by the product or the tests. [Radiated fields in 3D, case M](docs/packages/galerkin/radiation3d.md#case-m-a-perfectly-conducting-sphere).

## 한국어

- `galerkin`: **방사장 후처리를 완전 도체 구의 Mie 급수와 비교합니다.** 평면파 안의 ka = 1 구를 Gmsh로 메시하고 바깥 구를 흡수 면으로 두어 산란장으로 구동하면, 바깥 반지름 0.9 파장에서 패턴 오차 3.5e-2, 산란 단면적 오차 3.2e-2로 등록한 문턱을 충족하고, 둘 다 0.5 파장 경계보다 좋아집니다. 시험의 Mie 급수는 저장한 miepython 3.4.0(MIT) 값과 1e-10 안에서 일치하며, 제품과 시험은 miepython을 import하지 않습니다. [3D 방사장, 사례 M](packages/galerkin/radiation3d.md#사례-m-완전-도체-구).
