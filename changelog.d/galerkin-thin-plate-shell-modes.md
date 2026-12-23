# Changed

## English

- `galerkin`, `simcase`: **natural frequencies and buckling loads of very thin plates and shells are solved instead of refused.** From a thickness/span of about 1e-4 `solve_plate_modes`, `solve_plate_buckling` and their laminate and shell counterparts refused many structures because of rounding, such as an aluminium foil of 100 mm × 100 mm × 10 µm. They now solve these again through the strains, in plain double precision. Almost everything checked down to a thickness/span of 1e-6 is solved, within 1e-6 of the same equations in 80-bit arithmetic.
  - **Values at ordinary thickness do not change**, to the last digit. Where rounding had moved an earlier answer by more than 1e-8, mostly at a thickness/span of 1e-4 and below, it is solved again and changes by that much, at most 1e-6. On a fine mesh a value can change by about 1e-8 already at a thickness/span of 1e-3.
  - A structure that is still refused is told that its thickness is the cause.
  - The results have `rounding_error_estimate` for every mode, and the summaries of `mechanics.plate_modes2d`, `mechanics.shell_modes3d`, `mechanics.plate_buckling2d` and `mechanics.shell_buckling3d` its largest value: what rounding leaves in the squared frequency or the load factor. It says nothing about the mesh.
  - `relative_residual` keeps its meaning, but can be large for a very thin structure although the value is right. Judge by `rounding_error_estimate`.
  - [Very thin structures](docs/packages/galerkin/plate_shell_modes.md#very-thin-structures).

## 한국어

- `galerkin`, `simcase`: **아주 얇은 판과 쉘의 고유진동수와 좌굴 하중을 거부하지 않고 풉니다.** 두께/폭이 1e-4쯤부터 `solve_plate_modes`, `solve_plate_buckling`과 적층·쉘의 같은 함수들이 반올림 때문에 많은 구조를 거부했습니다. 100 mm × 100 mm × 10 µm 알루미늄 호일이 그랬습니다. 이제 이런 구조를 변형률을 거쳐 보통 배정밀도로 다시 풉니다. 두께/폭 1e-6까지 확인한 구조는 거의 모두 풀리며, 같은 식을 80비트로 푼 값과 1e-6 안에서 같습니다.
  - **보통 두께의 값은 바뀌지 않습니다.** 마지막 자리까지 같습니다. 전의 답이 반올림으로 1e-8 넘게 움직였던 곳(대개 두께/폭 1e-4 이하)은 다시 풀며, 그만큼, 많아야 1e-6 바뀝니다. 고운 메시에서는 두께/폭 1e-3에서도 값이 1e-8쯤 바뀔 수 있습니다.
  - 여전히 거부하는 구조에는 까닭이 두께라고 알려 줍니다.
  - 결과에 모드마다 `rounding_error_estimate`가 생겼고, `mechanics.plate_modes2d`, `mechanics.shell_modes3d`, `mechanics.plate_buckling2d`, `mechanics.shell_buckling3d`의 요약에는 그 가장 큰 값이 있습니다. 반올림이 진동수의 제곱이나 하중계수에 남긴 만큼이며, 메시의 오차는 말해 주지 않습니다.
  - `relative_residual`의 뜻은 그대로지만, 아주 얇은 구조에서는 값이 맞아도 클 수 있습니다. `rounding_error_estimate`로 판단하십시오.
  - [아주 얇은 구조](packages/galerkin/plate_shell_modes.md#아주-얇은-구조).
