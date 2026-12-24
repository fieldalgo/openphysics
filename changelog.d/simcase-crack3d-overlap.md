# Fixed

## English

- `simcase`: **`mechanics.crack3d` tells when the crack's faces overlap behind an open front.** A pull and a bending together can close a crack near its mouth while K_I > 0 at the front; the run said nothing. It now warns with `W-CRACK-FACES-OVERLAP`, as it does where K_I < 0. K_I now counts as negative below −2 % of the front's largest |K|, not −1 %: the mesh alone gave −1.1 % in cracks in pure shear, which were warned about. The numbers are unchanged; `crack_faces_overlap` in the summary is now true in both cases. [Overlapping faces](docs/packages/simcase/mechanics_crack3d.md#overlapping-faces).

## 한국어

- `simcase`: **`mechanics.crack3d`가 앞면은 열려 있는데 그 뒤에서 균열면이 겹치는 것을 알립니다.** 당김과 굽힘을 함께 주면 앞면의 K_I이 양수인 채로 입구 쪽이 닫힐 수 있는데, 실행은 아무 말도 하지 않았습니다. 이제 `W-CRACK-FACES-OVERLAP`으로 경고합니다. K_I < 0일 때와 같은 경고입니다. 이제 K_I이 앞면에서 가장 큰 |K|의 −1 %가 아니라 −2 %보다 작을 때 음수로 봅니다. 순수 전단인 균열에서도 메시 때문에 −1.1 %가 나와 필요 없이 경고했기 때문입니다. 값은 그대로이고, 요약의 `crack_faces_overlap`은 두 경우 모두 참입니다. [겹친 균열면](packages/simcase/mechanics_crack3d.md#겹친-균열면).
