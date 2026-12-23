# Added

## English

- Studio: **`GET /api/model3d/cad/worker` says which CAD worker Studio would run, without running it**: whether one is found and where (the variable, the installed wheel or PATH), the installed `openphysics-cad-worker` wheel's version beside simcase's, and the protocols and kernel revision a reply must carry. A worker reply of another protocol or kernel revision is still refused `CAD_VERSION`, now with both sides in `params` (`worker` and `studio`, each `{protocol, kernel_commit}`), so that the message can name them. A wheel of another release whose replies carry Studio's protocol and kernel revision is used as before.

## 한국어

- Studio: **`GET /api/model3d/cad/worker`가 Studio가 실행할 CAD 작업기를, 실행하지 않고 알려 줍니다**: 찾았는지와 어디서 찾았는지(변수, 설치된 휠, PATH), 설치된 `openphysics-cad-worker` 휠의 버전과 simcase의 버전, 응답이 가져야 할 프로토콜과 커널 리비전입니다. 다른 프로토콜이나 커널 리비전의 작업기 응답은 여전히 `CAD_VERSION`으로 거부하지만, 이제 `params`에 양쪽(`worker`, `studio`, 각각 `{protocol, kernel_commit}`)을 담아 문장이 둘을 말할 수 있습니다. 응답이 Studio의 프로토콜과 커널 리비전을 가지면 다른 릴리스의 휠도 전처럼 쓰입니다.
