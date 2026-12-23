# Fixed

## English

- `simcase` Studio: **a run is not ended without a word when another document is opened.** Opening another 3D file cancelled a 3D run that was going, and leaving Particles and rays cancelled its run. Both now ask to wait or to cancel it, and the words go when the run has ended. A server that has stopped answering no longer locks the page: after about 15 s, or a Cancel without an answer for 5 s, the page says so and another model can be opened. A late answer is still taken. On the Library the words lead back to the page with Cancel, a reload asks first, and a heat plate's run that another model ends is said. [Mesh and Run](docs/packages/simcase/studio_3d.md).
- `simcase` Studio: the model tree of a spinning component is in Korean on the Korean page, and *Things to check* says in words that linear tetrahedra are too few across a slender body (`W-P1-LOCKING`), with the advised element size. Other warnings are listed there by their sentence, not by their code. Its tables fit where the system font is slightly wider.

## 한국어

- `simcase` Studio: **다른 문서를 연다고 도는 풀이가 말없이 끝나지 않습니다.** 다른 3D 파일을 열면 돌던 3D 풀이가 취소되었고, 입자와 광선 화면을 떠나면 그 풀이가 취소되었습니다. 이제 둘 다 기다리거나 취소하라고 말하며, 그 말은 풀이가 끝나면 사라집니다. 답하지 않는 서버가 화면을 잠그지도 않습니다. 15초쯤 답이 없거나 취소에 5초 동안 답이 없으면 그렇게 말하고, 다른 모델을 열 수 있습니다. 늦게 온 답도 받습니다. 라이브러리에서는 그 말에서 취소 단추가 있는 화면으로 돌아갈 수 있고, 새로 고침은 먼저 묻습니다. 다른 모델을 열어 열 평판의 풀이가 끝나면 그렇게 말합니다. [메시와 실행](packages/simcase/studio_3d.md).
- `simcase` Studio: 도는 구성 요소의 모델 트리가 한국어 화면에서 한국어로 나옵니다. *확인할 것*은 가늘고 긴 물체의 두께에 1차 사면체가 모자란다는 경고(`W-P1-LOCKING`)를 글로 적고 권하는 요소 크기를 알려 줍니다. 다른 경고도 코드가 아니라 문장으로 적습니다. 시스템 글꼴이 조금 넓어도 표가 들어갑니다.
