# Changed

## English

- Studio CAD worker: **the list of a STEP file with many solids takes less time.** Each solid's volume, area and box were taken one after another once the kernel had checked the file. They are now taken at once, one solid per CPU. Listing a file of 260 solids takes 6.7 s instead of 11 s on 4 CPUs. A file of one solid takes as long as before. The replies are byte-identical.

## 한국어

- Studio CAD 작업자: **솔리드가 많은 STEP 파일의 목록이 더 빨리 나옵니다.** 지금까지는 커널이 파일을 검사한 뒤에 솔리드마다 부피, 넓이, 크기를 하나씩 계산했습니다. 이제 CPU마다 솔리드 하나씩 동시에 계산합니다. 솔리드 260개인 파일의 목록은 CPU 4개에서 11 s 대신 6.7 s가 걸립니다. 솔리드가 하나인 파일은 전과 같은 시간이 걸립니다. 응답은 바이트까지 같습니다.
