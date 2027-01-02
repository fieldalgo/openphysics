# Fixed

## English

- The 3D heat mesh check's page said that none of the judged thin-layer runs more than 5 % off went unwarned. That sort took its right answer from quadratic elements at h and h/2, which holds the check's own solve, so no miss could show. Against quadratic elements at h/3 one of 24 is silent: its lowest temperature is 12 % of the span too high (15 % against h/5) where the check read 2.4 % of the other sign. The page now says so, and that a mesh on which quadratic elements are wrong as well is not seen by the check. The layered slabs of the judging keep no silent run against h/3.

## 한국어

- 3D 열 메시 검사의 쪽은 판정한 얇은 층 실행 가운데 5 % 넘게 틀린 것이 모두 경고를 받았다고 적었습니다. 그 가르기는 참값을 h와 h/2의 이차 요소에서 얻었는데, 거기에 검사 자신의 풀이가 들어 있어 놓침이 나올 수 없었습니다. h/3의 이차 요소에 견주면 24건 가운데 1건이 조용합니다. 가장 낮은 온도가 폭의 12 %(h/5에 견주면 15 %) 높은데 검사는 반대 부호로 2.4 %로 읽었습니다. 이제 쪽이 이를 적고, 메시의 이차 요소도 함께 틀리는 곳은 검사가 보지 못한다고 말합니다. 판정의 층 판은 h/3에 견주어도 조용한 실행이 없습니다.
