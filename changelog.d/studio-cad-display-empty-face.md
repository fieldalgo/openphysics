# Fixed

## English

- Studio CAD: **a replayed body whose display tessellation has no triangle no longer fails as CAD_WORKER.** The empty owner and triangle lists were read as floating-point arrays, and counting the triangles of each face then raised an error, which the replay reported as "The SolidCore worker could not return a valid body". They are now read as integers, and such a face is listed with no triangles. A horn torus (a circle revolved about a tangent axis) was refused this way.

## 한국어

- Studio CAD: **표시용 테셀레이션에 삼각형이 하나도 없는 바디의 replay가 더 이상 CAD_WORKER로 실패하지 않습니다.** 빈 owner와 삼각형 목록이 부동소수 배열로 읽혀, 면마다 삼각형 수를 세는 곳에서 오류가 났고, replay는 이를 "The SolidCore worker could not return a valid body"로 알렸습니다. 이제 정수로 읽으며, 그런 면은 삼각형 없이 나열됩니다. 혼 토러스(접하는 축 둘레로 돌린 원)가 이렇게 거부되었습니다.
