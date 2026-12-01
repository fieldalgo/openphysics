# Changed

## English

- `simcase`: **`joule.steady3d` follows the 3D heat kinds' words.** A coded refusal shows its path once, a missing property reads "Thermal conductivity is missing for cu (region via); joule.steady3d needs it." and "Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small positive value).", names are written without quotes and lists without brackets, a refusal coded `E-CONTRACT` begins with its path ("physics.joule.prescribed_electric_potential.left: z0 and left share nodes; …"), the summary line lists `z0 1 V, z1 0 V` instead of a Python dict, and the run lines print 6 significant digits (only `log.txt` and the verbose print change; no result key). Codes and paths are unchanged. [Steady 3D Joule heating](docs/packages/simcase/joule_steady3d.md).

## 한국어

- `simcase`: **`joule.steady3d`가 3D 열 종류의 말을 따릅니다.** 코드가 붙은 거부는 경로를 한 번만 보이고, 빠진 속성은 "Thermal conductivity is missing for cu (region via); joule.steady3d needs it."와 "Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small positive value)."로 읽히며, 이름은 따옴표 없이, 목록은 대괄호 없이 씁니다. `E-CONTRACT` 거부는 경로로 시작하고("physics.joule.prescribed_electric_potential.left: z0 and left share nodes; …"), 요약 줄은 Python dict 대신 `z0 1 V, z1 0 V`로 나열하며, 실행 줄은 유효 숫자 6자리로 찍습니다(`log.txt`와 자세한 출력만 바뀌고 결과 키는 그대로). 코드와 경로는 그대로입니다. [3D 정상 Joule 가열](packages/simcase/joule_steady3d.md).
