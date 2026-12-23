# Changed

## English

- Studio CAD worker: **the surfaces of a package with many contacts are prepared for meshing in less time.** Each body was cut at its contacts one after another, and an underfill was asked for its face and its normal anew for each of its bumps. The bodies are now cut at once, one per CPU, and each body is asked once about all the points on it. For a package of 256 bumps with an underfill the meshing input takes 16 s instead of 27 s on 4 CPUs, and for 400 bumps 34 s instead of 61 s, after the file was listed. The replies are byte-identical.

## 한국어

- Studio CAD 작업자: **접촉이 많은 패키지의 표면을 메싱에 맞게 준비하는 시간이 줄었습니다.** 지금까지는 바디마다 접촉 부분을 하나씩 차례로 잘랐고, 언더필은 범프마다 면과 법선을 새로 물었습니다. 이제 CPU마다 바디 하나씩 동시에 자르고, 각 바디에는 그 위의 점 모두를 한 번에 묻습니다. 언더필이 있는 범프 256개 패키지의 메시 입력은, 파일을 목록으로 읽은 뒤 CPU 4개에서 27 s 대신 16 s, 400개는 61 s 대신 34 s가 걸립니다. 응답은 바이트까지 같습니다.
