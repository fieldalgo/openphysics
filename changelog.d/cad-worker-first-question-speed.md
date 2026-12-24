# Changed

## English

- CAD worker: **preparing an imported part of many faces for meshing takes less time on a machine with several cores.** The kernel fits a face's boundary the first time it is asked about that face, up to 0.3 s each on some imported parts; those first questions now run on several cores, and one round of them that was not needed is gone. Finding a point and a normal on each face of NIST STC-07 (304 faces) takes 4 s instead of 11 s on four cores. Replies are the same to the byte, on one core or several.

## 한국어

- CAD 작업기: **코어가 여러 개인 컴퓨터에서, 면이 많은 가져온 부품의 메시 준비가 빨라집니다.** 커널은 어떤 면을 처음 물을 때 그 면의 경계를 맞추며, 일부 가져온 부품에서는 면마다 최대 0.3초가 걸립니다. 이제 이 첫 질문을 여러 코어에서 하고, 필요 없던 한 차례는 하지 않습니다. NIST STC-07(면 304개)에서 면마다 점과 법선을 찾는 시간이 4코어에서 11초에서 4초로 줄었습니다. 응답은 코어가 하나든 여러 개든 바이트까지 같습니다.
