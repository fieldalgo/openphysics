# Fixed

## English

- CAD worker: **a planar face on a plane through the origin is meshed when the plane's point carries a rounding residue.** The worker snaps every point of a planar face normal to a coordinate axis to the plane's coordinate, read from the plane's point. A public STEP part (NIST D2MI 827-9999-904) has such a plane at z = -4.2e-47 instead of 0, and the mesher refuses coordinates below 2^-120 in magnitude other than 0: the mesh route failed with an unexpected error. A coordinate below 1e-30 in magnitude is now 0. The 211 mesh settings of the CAD part corpus give the same PLC and meshes.

## 한국어

- CAD 작업기: **원점을 지나는 평면의 점에 반올림 찌꺼기가 있어도 그 평면 면을 메시합니다.** 작업기는 좌표축에 수직인 평면 면의 모든 점을 평면의 좌표로 맞추고, 그 좌표는 평면의 점에서 읽습니다. 공개 STEP 부품(NIST D2MI 827-9999-904)에는 이런 평면이 0이 아니라 z = -4.2e-47에 있었습니다. 메셔는 0이 아닌 크기 2^-120 미만의 좌표를 받지 않으므로 메시 경로가 예기치 않은 오류로 실패했습니다. 이제 크기 1e-30 미만의 좌표는 0으로 씁니다. CAD 부품 모음의 메시 설정 211개는 PLC와 메시가 같습니다.
