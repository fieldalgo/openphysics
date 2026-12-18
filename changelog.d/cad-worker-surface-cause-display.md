# Changed

## English

- CAD worker: **the `CAD_MESH_UNSUPPORTED` `surface` refusal of a face that the kernel's tessellation gives no triangle (a horn torus) carries `params.cause` `display`**, so that Studio can leave out advice that does not apply there (a larger size or tolerance does not help). No other `surface` refusal carries `params.cause`. Studio's sentence for `CAD_WORKER` `display` without a face now reads "draws no part of a face" (in Korean, "어느 면").

## 한국어

- CAD 작업기: **커널 테셀레이션이 삼각형을 하나도 주지 않는 면(혼 토러스)의 `CAD_MESH_UNSUPPORTED` `surface` 거부에 `params.cause` `display`가 붙습니다.** Studio가 그 경우에 맞지 않는 조언(크기나 허용오차를 키우라는 말은 도움이 되지 않음)을 뺄 수 있게 하기 위해서입니다. 다른 `surface` 거부에는 `params.cause`가 없습니다. 면이 없는 `CAD_WORKER` `display`의 Studio 문장은 이제 "draws no part of a face"(한국어 "어느 면")로 읽힙니다.
