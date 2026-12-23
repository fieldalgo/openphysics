# Changed

## English

- Studio CAD worker: **the bodies of a model are measured at once, one per CPU.** The area and centroid of each face, and the volume and box of each body, were taken one body after another. In a package of hundreds of small bodies that was most of the time of a replay. Bodies of fewer than 32 faces are now measured at once; the faces of a larger one are measured on its own threads as before. Replaying a package of 256 bumps with spherical sides and 4 slabs takes 14 s instead of 37 s on 4 CPUs after the file was listed; with cylindrical bumps 5.8 s instead of 8.9 s. Peak memory and, on one CPU, the time are unchanged. The replies are byte-identical whatever the number of CPUs.

## 한국어

- Studio CAD 작업자: **모델의 바디를 CPU마다 하나씩 동시에 측정합니다.** 지금까지는 면의 넓이와 중심, 바디의 부피와 크기를 바디 하나씩 차례로 계산했습니다. 작은 바디가 수백 개인 패키지에서는 이것이 재생 시간의 대부분이었습니다. 이제 면이 32개보다 적은 바디는 동시에 측정하고, 더 큰 바디의 면은 전처럼 그 바디의 스레드로 계산합니다. 옆면이 구면인 범프 256개와 판 4개로 된 패키지의 재생은, 파일을 목록으로 읽은 뒤 CPU 4개에서 37 s 대신 14 s가 걸립니다. 원기둥 범프에서는 8.9 s 대신 5.8 s입니다. 최대 메모리는 그대로이고, CPU가 하나일 때는 시간도 그대로입니다. 응답은 CPU 수와 관계없이 바이트까지 같습니다.
