# Changed

## English

- CAD worker: **an assembly finds an inside point on its parts' plane faces only.** The assembly reply gives each plane, cylinder and cone face its geometry. A plane's normal is turned outward by asking the face's normal at a point inside it, and that point was looked for on every face, curved ones included, one kernel query each. It is now looked for on plane faces only, with the same point and the same normal as before. On an assembly of NIST STC-07 AP242 e3 placed twice and CTC-04 `rd` (304 and 517 faces), the replay took 44.6 s instead of 69.7 s with no cache, and 10.7 s instead of 33 s after the listing. Every reply is the same to the byte.

## 한국어

- CAD 작업기: **조립품이 부품의 평면에서만 안쪽 점을 찾습니다.** 조립품 답은 평면, 원기둥, 원뿔 면마다 형상을 줍니다. 평면의 법선은 그 면 안쪽 한 점에서 면의 법선을 물어 바깥쪽으로 돌리는데, 그 점을 곡면을 포함한 모든 면에서 커널 질의 하나씩으로 찾고 있었습니다. 이제 평면에서만 찾으며, 점과 법선은 전과 같습니다. NIST STC-07 AP242 e3(두 번 배치)과 CTC-04 `rd`(304면, 517면)로 만든 조립품에서 재생이 캐시 없이 69.7초에서 44.6초, 목록 뒤에는 33초에서 10.7초가 되었습니다. 모든 답은 바이트까지 같습니다.
