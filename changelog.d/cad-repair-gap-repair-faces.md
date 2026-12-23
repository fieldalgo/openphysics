# Fixed

## English

- CAD worker: **a `repair` whose only change is the kernel's bad-gap repair is no longer refused `CAD_WORKER` `history`** (contract version 16 sections 4.4 and 5.1). That step moves vertices and grows tolerances but returns no face history. Each face of its result is now matched to the one face of the repaired body with the same parameter rectangle, the same loops and the same parameter surface, all equal to the bit. An analytic face written back as its NURBS form counts as the same face. Every face is used once, and no owner is guessed: twin faces alike in all three are never told apart by their order. When the kernel's heal ran first, its face map must give the same faces. A face with no such match, or more than one, is refused `CAD_REPAIR` `history`, naming the face (`?<body>/<n>`). With this, NIST FTC-11 (AP242 edition 2), handed over by its import, is repaired at 0.01, 0.004 and 0.002 mm, and each of its 42 faces keeps its own STEP face. The listing now decides the closed-solid hand-over before any solid of the file is measured, on the body as the import reads it.

## 한국어

- CAD 작업기: **커널의 bad-gap 수리만 바꾼 `repair`를 더는 `CAD_WORKER` `history`로 거부하지 않습니다**(계약 버전 16 4.4절, 5.1절). 그 단계는 꼭짓점을 옮기고 허용오차를 키우지만 면 이력을 돌려주지 않습니다. 이제 결과의 각 면을, 수리한 몸체에서 매개변수 사각형·루프·매개변수 곡면이 비트까지 같은 단 하나의 면에 맞춥니다. NURBS 형태로 다시 쓰인 해석 면도 같은 면으로 봅니다. 면마다 한 번씩만 쓰며 주인을 짐작하지 않습니다. 세 가지가 모두 같은 쌍둥이 면을 순서로 가려내지도 않습니다. 커널의 heal이 먼저 돌았으면 그 면 대응도 같은 면을 가리켜야 합니다. 그런 면이 없거나 둘 이상이면 그 면(`?<body>/<n>`)을 짚어 `CAD_REPAIR` `history`로 거부합니다. 이로써 가져오기가 넘긴 NIST FTC-11(AP242 2판)이 0.01, 0.004, 0.002 mm에서 수리되고, 42면 모두 자기 STEP 면을 지킵니다. 목록은 닫힌 솔리드 넘김을 파일의 어느 솔리드도 측정하기 전에, 가져오기가 읽은 그대로의 몸체로 판정합니다.
