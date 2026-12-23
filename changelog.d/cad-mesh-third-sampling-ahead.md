# Changed

## English

- CAD meshing: **on a machine of two cores or more, the third sampling a model may need is made beside the second.** Where the first sampling leaves cone or sphere faces under the lattice's smallest angle, the worker samples again with those faces laid again and, if that still leaves such faces, a third time with their rims sampled alike. That third sampling, with the faces of the first, is now made at once in a second thread on copies of the bodies; it is taken exactly where the samplings one after another would make it (the second leaves no other face under the angle), and dropped otherwise. Every answer is byte for byte the one before; the public NIST FTC-07 rd and STC-07 e3 at h 20.32, which need all three samplings, save about one sampling's time.

## 한국어

- CAD 메시: **코어가 둘 이상인 기계에서는 모델에 필요할 수 있는 셋째 표본을 둘째 표본과 나란히 만듭니다.** 첫 표본이 격자의 가장 작은 각 아래의 원뿔·구 면을 남기면, 작업기는 그 면들을 다시 놓아 다시 표본하고, 그래도 그런 면이 남으면 테를 같게 표본해 세 번째로 표본합니다. 이제 첫 표본의 면으로 하는 그 셋째 표본을 몸체의 사본 위에서 둘째 스레드로 곧바로 만듭니다; 차례로 하던 표본이 바로 그 표본을 만들 때(둘째가 각 아래의 다른 면을 남기지 않을 때)만 쓰고, 아니면 버립니다. 모든 답은 전과 바이트까지 같습니다; 세 표본이 모두 필요한 공개 NIST FTC-07 rd와 STC-07 e3(h 20.32)는 표본 하나쯤의 시간을 줄입니다.
