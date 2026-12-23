# Changed

## English

- Studio CAD worker: **the list of a STEP file with many solids takes less time.** Each solid's volume, area and box were taken one after another, after the kernel had checked the file. They are now taken at once, while that check runs. Listing a file of 260 solids takes about 10 s instead of 14 s on 4 CPUs. A file of one solid takes as long as before when measuring is a small part of its list, or when the kernel first has to heal the solid. The replies are byte-identical.

## 한국어

- Studio CAD 작업자: **솔리드가 많은 STEP 파일의 목록이 더 빨리 나옵니다.** 지금까지는 커널이 파일을 검사한 뒤에 솔리드마다 부피, 넓이, 크기를 하나씩 계산했습니다. 이제 그 검사가 도는 동안 동시에 계산합니다. 솔리드 260개인 파일의 목록은 CPU 4개에서 약 14 s 대신 약 10 s가 걸립니다. 솔리드가 하나인 파일은 측정이 목록 시간의 작은 부분이거나 커널이 먼저 솔리드를 고쳐야 할 때는 전과 같은 시간이 걸립니다. 응답은 바이트까지 같습니다.
