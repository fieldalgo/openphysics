# Changed

## English

- Studio CAD: **large parts are rebuilt and meshed sooner.** For a body of 400 faces or more the worker asks the kernel for a face's normals through a body of that face alone, and made that body, and the kernel's costly first fit of it, again for each of up to four steps. It is now made once in a request, on as many cores as the machine has. The first mesh of NIST CTC-04 in a 20 mm air box takes 55 s on 4 cores, where it was stopped at the limit of 64 s before. Replies are the same to the byte.

## 한국어

- Studio CAD: **큰 부품을 더 빨리 다시 만들고 메시합니다.** 면이 400개 이상인 물체에서 작업기는 면의 법선을 그 면 하나만 담은 물체로 커널에 묻는데, 이 물체와 커널의 오래 걸리는 첫 맞춤을 많게는 네 단계에서 매번 다시 만들었습니다. 이제 요청 하나에서 한 번만, 컴퓨터의 코어 수만큼 나누어 만듭니다. 20 mm 공기 상자 안 NIST CTC-04의 첫 메시는 코어 4개에서 55초가 걸리며, 전에는 64초 한도에서 멈췄습니다. 응답은 바이트까지 같습니다.
