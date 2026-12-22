# Changed

## English

- Studio CAD worker: **the face table is measured on up to four threads.** Each face's area and centroid is an exact integral of its own, but they were taken one after another, a fifth of the replay time of the public NIST STEP files. Each further thread now measures its own copy of the body, made from the same record, so replies are byte-identical whatever the number of threads. Seven NIST files of 208 to 663 faces replay in 53.9 s instead of 72.9 s in total on 4 CPUs (18 to 41 % less per file), with 1 to 19 MiB more peak memory. A body of fewer than 32 faces, or a machine with one CPU, is measured as before.

## 한국어

- Studio CAD 작업자: **면 표를 최대 네 개의 스레드로 계산합니다.** 면마다 넓이와 중심은 서로 독립인 정확한 적분인데, 지금까지는 하나씩 차례로 계산했고 공개 NIST STEP 파일의 재생 시간 가운데 5분의 1을 차지했습니다. 이제 추가된 스레드는 같은 기록에서 만든 바디 사본을 따로 계산하므로, 스레드 수와 관계없이 응답이 바이트까지 같습니다. 면이 208~663개인 NIST 파일 7개의 재생은 CPU 4개에서 합계 72.9 s 대신 53.9 s가 걸리고(파일마다 18~41 % 감소), 최대 메모리는 1~19 MiB 늘어납니다. 면이 32개보다 적은 바디나 CPU가 하나인 기계에서는 전과 같이 계산합니다.
