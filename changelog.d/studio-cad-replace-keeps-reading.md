# Changed

## English

- Studio: **replacing an imported file keeps how its imports read it.** Replace… no longer adds `"surfaces": "analytic"` to the imports of the file it replaces: an import keeps the key if it had it and stays without it otherwise, so a replacement cannot change the kinds and references of the model's faces. A new import still reads revolved lines as the surfaces they are.

## 한국어

- Studio: **가져온 파일을 교체해도 가져오기의 읽기는 그대로입니다.** 교체…는 더 이상 바꾸는 파일의 가져오기에 `"surfaces": "analytic"`을 더하지 않습니다. 키가 있던 가져오기는 지니고 없던 것은 없는 채로 두므로, 교체가 모델 면의 종류와 참조를 바꾸지 않습니다. 새 가져오기는 여전히 회전 직선을 원래 곡면으로 읽습니다.
