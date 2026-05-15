# EasyDFT 部署指南

EasyDFT 有三条分发路径。**先选一条试用，后面再加另外两条都行**。

| 路径 | 用户体验 | 部署难度 | 推荐场景 |
|---|---|---|---|
| **A. Streamlit Cloud (网页版)** | 打开一个 URL 就用，零安装 | ★☆☆ | 主要入口，给广大新手 |
| **B. Python + pip** | 装 Python → 一行 pip → 一行命令 | ★★☆ | 想要本地运行的科研用户 |
| **C. PyInstaller 桌面 .exe** | 双击就开 | ★★★ | 没装 Python 的纯小白 |

---

## A. Streamlit Cloud（推荐先做这条）

### 一次性准备

1. **GitHub 账号** —— 没有就在 https://github.com 注册（免费）
2. **Streamlit Cloud 账号** —— 用 GitHub 登录 https://share.streamlit.io（免费）
3. 把 EasyDFT 代码推到一个 GitHub 仓库

### 把代码推到 GitHub

在 `c:/Users/19621/Desktop/Lab/EasyDFT/` 目录里：

```powershell
git init
git add .
git commit -m "Initial EasyDFT release"

# 在 github.com 上新建一个空仓库，比如 https://github.com/<你的用户名>/EasyDFT
# 然后：
git remote add origin https://github.com/<你的用户名>/EasyDFT.git
git branch -M main
git push -u origin main
```

> **第一次用 Git**？先装 https://git-scm.com，第一次 push 会让你输 GitHub 密码或 Personal Access Token。

### 在 Streamlit Cloud 部署

1. 登录 https://share.streamlit.io
2. 点 **"New app"**
3. **Repository**：选你刚才那个 GitHub 仓库
4. **Branch**：`main`
5. **Main file path**：`streamlit_app.py`（**已经为你准备好了**）
6. 点 **"Deploy"**

Streamlit Cloud 会自动：
- 读 `requirements.txt` 装 Python 依赖
- 读 `packages.txt` 装系统依赖（xtb 在这里被自动 apt install）
- 读 `.streamlit/config.toml` 配置 UI
- 启动 `streamlit_app.py`

**3-5 分钟后** 你会拿到一个 URL，比如 `https://easydft.streamlit.app`，发给任何人都能用。

### 之后的更新

```powershell
git add .
git commit -m "fix something"
git push
```

Streamlit Cloud 会自动重新部署。

---

## B. Python + pip（科研用户友好版）

### 给用户的安装步骤

把整个 EasyDFT 文件夹打包成 zip 分发，附一份"安装说明"：

1. 装 Python 3.10 或更新（https://python.org）
2. 解压 EasyDFT.zip
3. 打开 PowerShell / 终端，cd 到 EasyDFT 文件夹
4. `pip install -r requirements.txt`
5. **双击 `launch_easydft.bat`**（Windows）或 **运行 `./launch_easydft.sh`**（Linux/macOS）

启动脚本会：
- 自动检查 Python 是否装好
- 自动 pip install 依赖（首次运行有点慢）
- 启动 GUI 在 http://localhost:8501

### 可选：xtb 二进制

启动脚本不会自动装 xtb。用户想要 xTB 预优化，README 里有装的步骤。

---

## C. PyInstaller 桌面 .exe（最高门槛但最友好）

### 构建（在 Windows 上）

```powershell
pip install pyinstaller
pyinstaller easydft.spec
```

构建过程：5-10 分钟。结果：`dist/easydft/` 整个文件夹，含 `easydft.exe` 和所有依赖。

### 可选：捆绑 xtb.exe

构建前：
1. 下载 https://github.com/grimme-lab/xtb/releases 的 Windows 二进制
2. 把里面的 `xtb.exe` 放到 `c:/Users/19621/Desktop/Lab/EasyDFT/bin/xtb.exe`
3. 重新跑 `pyinstaller easydft.spec`

spec 文件会自动把 `xtb.exe` 打进 `dist/easydft/bin/` 里。

### 分发

把整个 `dist/easydft/` 文件夹打包成 zip，用户解压后**双击 `easydft.exe`**。会在终端里启动，再自动开浏览器到 http://localhost:8501。

### 关于桌面打包的真实情况（务必知道）

- **包大小**：300-500 MB（RDKit + Streamlit + PyTorch 如果 RXNMapper 也装了 + cclib + 各种）
- **首次启动慢**：10-20 秒（解压 + 启动 Streamlit）
- **不能跨平台构建**：Windows 上构建只能给 Windows 用户用；Linux/macOS 用户需要在各自平台上重跑 `pyinstaller`
- **PyInstaller + RDKit 偶尔出问题**：极少数情况下需要手动加 hidden imports

---

## 我的建议路径

1. **现在**：先做 A（Streamlit Cloud）。半小时搞定，立刻有公网入口。
2. **如果有用户反馈想要离线**：再做 B（pip 路径），就发一个 zip。
3. **如果有用户连 Python 都不想装**：再做 C（PyInstaller）。这部分留到最后，因为最折腾。

A 是 80% 用户场景，B 是 15%，C 是 5%。**优先级排错了等于自找麻烦**。
