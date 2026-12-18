# Fixed

## English

- CAD worker: **after the samples inside free-form faces are moved to break symmetry, the feet of their sides on the face's chart are found again**, so `deviation_mm` measures each side where it now lies. A side's midpoint after the move was measured against the foot found before it, which overstated (or could understate) the deviation: MQ8 (a helix sweep at h 0.5 mm and curve tolerance 0.01 mm) reported 1.002 times the tolerance, and 0.9918 times when measured again. Over the 517 recorded mesh requests, 15 report a smaller `deviation_mm` and nothing else changes (points, facets, triangle counts and angles are the same); the largest deviation is now 0.9992 times the tolerance.

## 한국어

- CAD 작업기: **자유곡면 안쪽 표본을 대칭을 깨려고 옮긴 뒤에는, 그 표본에 닿는 변의 chart 위 발(foot)을 다시 찾습니다.** 그래서 `deviation_mm`이 각 변을 지금 놓인 자리에서 잽니다. 전에는 옮긴 뒤의 변 중점을 옮기기 전에 찾은 발과 비교해 편차를 크게(또는 작게) 보고할 수 있었습니다. MQ8(h 0.5 mm, 곡선 허용오차 0.01 mm인 나선 스윕)은 허용오차의 1.002배를 보고했지만, 다시 재면 0.9918배였습니다. 기록된 메시 요청 517개 중 15개의 `deviation_mm`이 작아지고, 그 밖에 바뀌는 것은 없습니다(점, facet, 삼각형 수, 각도가 같음). 이제 가장 큰 편차는 허용오차의 0.9992배입니다.
