# Added

## English

- `simcase`: **the sound of a vibrating solid in open air or water, as a document.** `mechanics.vibroacoustic_exterior3d` takes the solid alone, names the fluid around it by `surrounding_material`, and gives the displacement, the surface pressure, the pressure at named points, the radiated power and the sound power level at up to 100 frequencies. Loads, supports and damping are those of `mechanics.harmonic3d`; an incident plane wave is optional. Every warning of the solver, such as a mesh too coarse for the solid's shear wavelength, is a diagnostic that `--strict` stops on. Example: `vibrating_block_in_water`. [A solid vibrating in an unbounded fluid, and its sound](docs/packages/simcase/mechanics_vibroacoustic_exterior3d.md).

## 한국어

- `simcase`: **트인 공기나 물속에서 진동하는 고체의 소리를 문서로 풉니다.** `mechanics.vibroacoustic_exterior3d`는 고체만 그리고 둘레 유체를 `surrounding_material`로 적으며, 주파수 100개까지 변위, 표면 음압, 이름 붙인 점의 음압, 방사 파워, 음향 파워 레벨을 냅니다. 하중, 지지, 감쇠는 `mechanics.harmonic3d`와 같고 입사 평면파를 더할 수 있습니다. 고체의 전단 파장에 비해 거친 메시 같은 풀이기의 경고는 모두 진단이 되고, `--strict`는 그때 멈춥니다. 예제: `vibrating_block_in_water`. [무한 유체 속에서 진동하는 고체와 그 소리](packages/simcase/mechanics_vibroacoustic_exterior3d.md).
