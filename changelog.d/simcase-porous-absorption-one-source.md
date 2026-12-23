# Changed

## English

- `simcase`: a document that asks for the `sound_absorption_coefficient` at one boundary while another boundary also drives (a nonzero `outward_normal_velocity` or `prescribed_acoustic_pressure`) is refused before meshing (`E-CONTRACT` at `absorption.at`). Before, the coefficient was silently wrong: in the shipped impedance tube, 1 mm/s more at the far end gave 0.660 for 0.207 at 500 Hz, and -1 mm/s gave -1.08 at 2000 Hz. A pressure-release boundary (0 Pa) is still allowed.

## 한국어

- `simcase`: 한 경계에서 `sound_absorption_coefficient`를 구하는데 다른 경계도 구동하는(0이 아닌 `outward_normal_velocity`나 `prescribed_acoustic_pressure`) 문서는 메시 전에 거절됩니다(`absorption.at`에서 `E-CONTRACT`). 전에는 계수가 말없이 틀렸습니다. 배포 임피던스 관에서 먼 끝에 1 mm/s를 더하면 500 Hz에서 0.207 대신 0.660이 나왔고, -1 mm/s면 2000 Hz에서 -1.08이 나왔습니다. 압력 해방 경계(0 Pa)는 여전히 됩니다.
