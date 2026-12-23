# Fixed

## English

- CAD meshing: **a sphere face refused because the kernel's own triangles fold across its edge is sampled again, seeded from its edge samples and the kernel's points on it alone.** On a concave corner where three R5 fillets meet (the public NIST CTC-04 face 14302), the kernel puts a cluster of points up to 0.16 mm outside the trimmed face. Seeded from those triangles, the face folded and was refused `surface`. It is now sampled again from its edge samples and the kernel points inside the face, triangulated in the sphere's stereographic plane. Only a model whose first sampling refuses a sphere face does this; every other model is sampled exactly as before, and a model whose refusal this does not lift is answered as before.

## 한국어

- CAD 메시: **커널 자신의 삼각형이 모서리를 넘어 접혀 거부된 구 면을, 모서리 표본과 그 면 위의 커널 점만으로 다시 나눕니다.** 반지름 5의 필렛 셋이 만나는 오목한 구석(공개 NIST CTC-04 면 14302)에서, 커널은 잘린 면 밖 0.16 mm까지 점을 덩어리로 놓습니다. 그 삼각형으로 씨앗을 놓으면 면이 접혀 `surface`로 거부되었습니다. 이제 그 면을 모서리 표본과 면 안의 커널 점만으로, 구의 입체사영 평면에서 삼각분할해 다시 나눕니다. 첫 나눔이 구 면을 거부한 모델만 이렇게 하고, 다른 모델은 모두 전과 똑같이 나눕니다. 이로써 거부가 풀리지 않는 모델도 전과 같은 답을 받습니다.
