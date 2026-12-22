# Fixed

## English

- CAD worker: **a part whose flat end is written as a surface of revolution can be meshed**; the replay for meshing ran past its 30 s limit (`CAD_WORKER` `timeout`). The kernel reads such an end as a spline surface, and the sampler split each flat quad on it about a centre that stayed in the plane, making more flat quads every round. A quad whose centre stays in its plane is now left whole. A quarter tube written this way meshes at 4, 2 and 1 mm. The meshing replies of 35 other STEP files are unchanged.

## 한국어

- CAD 작업기: **평평한 끝면을 회전면으로 쓴 부품도 메시할 수 있습니다.** 전에는 메시용 재생이 30 s 한도를 넘었습니다(`CAD_WORKER` `timeout`). 커널은 이런 끝면을 스플라인 곡면으로 읽는데, 표본 추출이 그 위의 평평한 사각형을 평면을 벗어나지 않는 중심에서 나눠 라운드마다 평평한 사각형을 늘렸습니다. 이제 중심이 평면에 머무는 사각형은 나누지 않습니다. 이렇게 쓴 사분원 관은 4, 2, 1 mm에서 메시됩니다. 다른 STEP 파일 35개의 메시용 응답은 그대로입니다.
