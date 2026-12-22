# Fixed

## English

- CAD worker: **a curved or planar face whose plane coordinates carry a rounding residue at 0 is meshed.** The triangulation behind lattice sampling refuses a non-zero coordinate below 2^-142 in magnitude; public STEP parts (NIST FTC-08, STC-10 and D2MI 827-9999-904, -906, -908) have boundary points at about -4.2e-47, and their faces were refused as `surface`. Such a coordinate is now 0; every value the triangulation takes is passed on unchanged, so meshes that worked are the same.

## 한국어

- CAD 작업기: **평면 좌표에 0의 반올림 찌꺼기가 있는 곡면·평면 면을 메시합니다.** 격자 표본의 삼각분할은 크기 2^-142 미만의 0 아닌 좌표를 받지 않습니다. 공개 STEP 부품(NIST FTC-08, STC-10, D2MI 827-9999-904·906·908)에는 경계점이 약 -4.2e-47에 있어 그 면이 `surface`로 거부되었습니다. 이제 그런 좌표는 0으로 씁니다. 삼각분할이 받는 값은 그대로 넘기므로 되던 메시는 같습니다.
