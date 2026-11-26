# porousHeatTransfer

## 1. 项目简介

`porousHeatTransfer` 是一套基于 OpenCFD 发布的 OpenFOAM-v2406 开发的多孔介质传热求解软件，面向 64 位 Linux 操作系统。

软件包含两个求解器，分别用于多孔介质区域以及固体、多孔介质和流体组成的多区域系统中的对流、导热与辐射传热过程求解。

### 1.1 求解器介绍

**（1）porousHeatTransferPimpleFoam**

用于求解多孔介质内的流动与传热问题，实现多孔介质内对流、导热与辐射传热过程的数值模拟。

**（2）chtPorousMultiRegionFoam**

用于求解固体、多孔介质和流体组成的多区域传热问题，实现不同区域内及相关区域之间的对流、导热与辐射传热过程的数值模拟。

## 2. 运行环境

编译和运行本软件需要满足以下环境要求：

- 64 位 Linux 操作系统；
- OpenCFD 发布的 OpenFOAM-v2406；
- 正确加载 OpenFOAM-v2406 运行环境。

## 3. 源代码目录结构

解压源码后，项目目录结构如下：

```text
porousHeatTransfer/
├── Allwmake
├── porousTools/
│   ├── Make/
│   ├── derivedFvPatchFields/
│   └── heatTransferModel/
├── solvers/
│   ├── chtPorousMultiRegionFoam/
│   └── porousHeatTransferPimpleFoam/
└── src/
    ├── finiteVolume/
    ├── thermoTools/
    └── thermophysicalModels/
```

## 4. 编译安装

### 4.1 解压源代码

将源码压缩包 `porousHeatTransfer.zip` 复制到 `$HOME/OpenFOAM/` 目录下，然后在终端中执行：

```bash
cd "$HOME/OpenFOAM"
unzip porousHeatTransfer.zip
```

### 4.2 检查源代码目录

执行以下命令检查源码是否正确解压：

```bash
cd "$HOME/OpenFOAM/porousHeatTransfer"
tree -L 2
```

确认目录结构与上文所示一致。

### 4.3 编译

确认 OpenFOAM-v2406 环境已经正确加载后，执行：

```bash
cd "$HOME/OpenFOAM/porousHeatTransfer"
./Allwmake -j 8
```

其中，`-j 8` 表示使用 8 个并行任务进行编译，可根据计算机硬件配置调整并行任务数。

### 4.4 检查编译结果

编译成功后，将在 `$FOAM_USER_APPBIN` 指向的目录下生成以下两个可执行程序：

- `porousHeatTransferPimpleFoam`
- `chtPorousMultiRegionFoam`

可通过以下命令检查：

```bash
ls "$FOAM_USER_APPBIN/porousHeatTransferPimpleFoam" \
   "$FOAM_USER_APPBIN/chtPorousMultiRegionFoam"
```

## 5. 求解器选择

根据计算区域和实际物理问题选择相应求解器：

- **单一多孔介质区域：** 使用 `porousHeatTransferPimpleFoam`。
- **固体—多孔介质—流体多区域系统：** 使用 `chtPorousMultiRegionFoam`。
