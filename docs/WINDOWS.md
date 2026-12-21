# Primer WebApp Windows 便携版

1. 从 GitHub Release 下载文件名含 `windows-x64` 的 ZIP。可在 PowerShell 运行 `Get-FileHash -Algorithm SHA256 -LiteralPath "<ZIP文件名>"`，与同页 `SHA256SUMS.txt` 中的对应值比对。
2. 右键 ZIP，选择“全部解压缩”。打开解压后的文件夹，双击 `run.bat`。软件自带 Python 和锁定依赖，运行时无需联网安装。启动时会检查运行时、Streamlit 和 SQLite。
3. 浏览器会自动打开。如果浏览器未打开，请访问 **http://127.0.0.1:8501**。保留启动窗口，按 Ctrl+C 或关闭窗口可停止服务。如果提示端口被占用，关闭另一个占用 8501 的程序后重试。
4. 在侧栏选择 **Register** 创建本机账号，再切换 **Login** 登录。通过 **Backbones** 添加自己的骨架，通过 **Genes (Batch Import)** 导入输入，再在 **Design (Batch)** 工作。软件附带人工示例和通用表格，可通过 **History** 重导出历史结果。

此包面向 Windows x64，已在 Windows 11 x64 验证。解压失败时可改用更短的目录路径重新解压。升级时解压到新目录，默认用户数据仍位于 `%USERPROFILE%\.local\share\primer-webapp`。如已设置 `PRIMER_STATE_DIR`、`DB_PATH` 或私有资源路径，以实际配置为准。

应用默认仅接受本机连接。GenBank 导出可独立使用。可选的 SnapGene 图谱转换需要外部安装的授权软件。实际送测使用的模板、参考图谱和项目数据由使用者自行配置。

包内 `requirements-lock.txt` 列出依赖版本，`runtime/LICENSE.txt` 是 Python 许可，各依赖的许可随对应的 `*.dist-info` 目录附带。
