# Changed

## English

- CAD worker: **a replay whose display mesh gives some face no triangle is refused with `CAD_WORKER`, `params.reason` `display` and `params.face`** (the face's reference or its `?<body>/<n>` tag), for parts and assemblies, instead of returning a model with a face Studio cannot draw or pick. The pinned kernel's tessellation gives a horn torus (a circle revolved about an axis at its radius) no triangle; its replay was refused as a generic CAD_WORKER "could not return a valid body".

## 한국어

- CAD 작업기: **표시용 메시가 어떤 면에 삼각형을 하나도 주지 않는 replay는 `CAD_WORKER`, `params.reason` `display`, `params.face`(면의 reference 또는 `?<body>/<n>` 태그)로 거부됩니다.** 부품과 조립체 모두 해당하며, 전에는 Studio가 그리거나 고를 수 없는 면을 가진 모델을 그대로 돌려주었습니다. 고정된 커널의 테셀레이션은 혼 토러스(반지름만큼 떨어진 축 둘레로 돌린 원)에 삼각형을 주지 않으며, 그 replay는 일반 CAD_WORKER "could not return a valid body"로 거부되었습니다.
