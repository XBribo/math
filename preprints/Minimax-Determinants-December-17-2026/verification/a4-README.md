# 四阶证书重放

使用 Node.js 及支持 `__int128` 的 C++ 编译器。命令从本目录运行。

## 有理标号的精确最小值

```sh
node verify_a4.js 1000000000000000000 \
  -997770627158780027 -935151215316208929 -806451271659005318 \
  -585170966703545197 -230031490560689346 70085853695834741 \
  322130391939240461 546908679696634833 782611632165885419
```

## 代数盒、取等式和间隔

```sh
c++ -O2 -std=c++17 extract_new.cpp -o a4-extract
printf '%s\n' '-1071348053 -1004110972 -865920459 -628322541 -246994432 75254112 345884875 587238723 840322841' \
  | ./a4-extract > near-new.txt
python3 check_local_new.py
node a4_phase_active.js
node a4_phase_prefix.js
node a4_phase_obstruction.js
```

`near-new.txt` 由上述整数枚举产生；Python 使用标准库 `fractions.Fraction`。
四阶相邻交换补充节的三个 JS 文件分别重放取等类型与交换数、顶端余子式前缀、精确奇异性障碍的循环列序。

## 普适 0.08 上界

```sh
cd a4-upper-certificate
node verify_low.js
node verify_middle.js
node verify_high_signed_corrected.js
```

`upper-four.tex` 及本目录下的 Markdown 文件给出枚举所用的不等式和实体排布。
高宽度脚本须使用明确遍历全部中点符号的修正版。
