# Fixed

## English

- 3D display: **the drawn circles' vertices are the same on every platform.** The n-gon that draws a circle took numpy's cos and sin, whose last bit differs between the math libraries of Linux, macOS and Windows; the faces' constrained Delaunay triangulation of the nearly cocircular ring points then took other diagonals there, so the drawings (and the tests that pin them) differed by platform. The angles' cos and sin are now each correctly rounded (a 60-digit decimal series, cached per number of sides). On Linux this moves 85 of the values used at 48 to 256 sides by one bit, so drawings recorded on Linux are recorded again.

## 한국어

- 3D 표시: **그려지는 원의 꼭짓점이 모든 플랫폼에서 같아졌습니다.** 원을 그리는 n각형은 numpy의 cos·sin을 썼는데, 그 끝 비트가 Linux·macOS·Windows의 수학 라이브러리마다 달랐습니다. 그러면 거의 같은 원 위에 있는 고리 점들을 면의 제약 Delaunay 삼각분할이 다른 대각선으로 나누어, 그림(과 그것을 고정한 시험)이 플랫폼마다 달라졌습니다. 이제 각 각도의 cos·sin을 정확히 반올림합니다(60자리 십진 급수, 변의 수마다 캐시). Linux에서도 48–256변에 쓰이는 값 중 85개가 한 비트 움직이므로, Linux에서 기록한 그림을 다시 기록합니다.
