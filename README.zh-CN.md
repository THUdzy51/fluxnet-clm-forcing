# FLUXNET 站点气象 → CLM 单点强迫场

这是从实际运行脚本中整理的可复用工作流：将 FLUXNET/ONEFlux FULLSET 的半小时或小时气象资料，转换成 CLM5 legacy DATM/CLM1PT 可以读取的逐小时强迫，同时保留时间区间、质量标记、额外补齐来源、单位转换和文件哈希。

代码与具体物理方案无关，可服务于原始 CLM 和修改后的 CLM 的受控对照。**同一个站点只生成一套强迫；多个观测深度共用该强迫和同一土柱模拟。** 仓库为私有，供经授权的协作者复用；原始站点数据不随代码分发。

## 当时具体怎么做

1. **建立站点清单。** 从站点—深度表中筛选目标记录，再按站点去重。记录官方经纬度、固定 UTC 时差、仪器高度、原始文件和每个深度的土温/水分变量。站点位置与原表不一致时保留两份记录，使用核实后的坐标选择 CLM 网格。
2. **读取已有 FULLSET 气象。** 七项主要输入是 `TA_F、VPD_F、PA_F、SW_IN_F、LW_IN_F、P_F、WS_F`，同时读取各自的 `*_F_QC`。这些是已整合产品，包含实测、正常补缺和 ERA 补齐，不等于七项始终实测。
3. **统一时间轴。** 按 `UTC = 本地标准时 − UTC_OFFSET` 同时换算区间起止时刻，不应用夏令时。检查时间唯一、连续、区间长度一致，再组织完整 UTC 小时。UTV 的时差是 −7 小时，因此本地 00:00 对应 UTC 07:00。
4. **处理边界和缺测。** UTC 年初、或 FULLSET 内缺测/不合理的驱动值，优先用对应站点的 ERA5/ERA-Interim 配套资料补齐，逐项标记。历史批处理允许辅助 ERA 内被有效数据包围的至多 3 小时短缺口插值；这属于当次处理规则。
5. **先计算比湿，再聚合。** 温度、VPD 和气压的单位分别为 ℃、hPa、kPa；先换算水汽压和比湿，再平均成小时值。这样保留非线性换算的正确顺序。发现明显负水汽压时，使用物理一致的 RH 恢复，绝不把异常值直接裁成接近零的空气湿度。
6. **降水守恒。** `P_F` 是原始区间内的累计降水量。半小时记录先除以 1,800 秒，小时记录除以 3,600 秒，再求小时平均通量；核对 `Σ原始降水量 = Σ小时通量×3,600`。
7. **组织 NO_LEAP 数据。** 按日期剔除 2 月 29 日；3 月 1 日仍是 3 月 1 日。原始观测导出保留闰日和标记。输出每年的 NetCDF、`time_bounds` 和 DATM stream 模板。
8. **输入和模型分两层核查。** 输入检查包括时钟、单位、物理范围、降水总量、来源与哈希。模型短试跑再核对 CLM 实际使用的 `TBOT`、`RAIN+SNOW` 与准备的时间区间和总量是否一致。输入检查通过不代表模型已完成或达到稳态。

## 湿度资料究竟来自哪里

起点是每站 FULLSET 与同目录配套 ERA；二者仍无法构造可靠比湿的区间，历史批处理才使用额外的独立湿度资料。恢复顺序为：

**有效站点辅助 ERA 的 RH → 可用的实测 RH → 独立 WFDE5/ERA5 的 RH。**

历史使用 WFDE5 v2.1 的配套 `Qair/Tair/PSurf`，并在无法覆盖的时段使用明确指定 ERA5 的温度和露点。独立 RH 映射到原始区间中点，再结合保留的站点温度、气压计算比湿。WFDE5 和独立 ERA5 并非原来 `FLUX_AMF` 目录中已有的 FULLSET 数据，必须分别标记和引用。

本仓库提供独立点数据到 RH 缓存的转换接口，不自动下载、不默默切换数据源。计算节点可只读取预先准备并经过哈希核对的缓存。

## 如何运行

```bash
python -m pip install .
python -m fluxnet_clm_forcing demo demo
python -m fluxnet_clm_forcing validate demo/output
```

示例自动生成两年**合成数据**并完成转换。真实数据准备时，修改 [US-UTV 配置示例](examples/us-utv.example.json)，再运行：

```bash
python -m fluxnet_clm_forcing prepare examples/us-utv.example.json
python -m fluxnet_clm_forcing batch examples/campaign.example.json
```

配置中的路径相对配置文件解析；输出目录必须为空或不存在，避免覆盖已经验证的输入。批处理按站点分别记录成功与失败，失败站点不会被悄悄删除。

## 生成逐小时 CO₂ 强迫

生成气象强迫后，用包含 `CO2_F_MDS` 和 `CO2_F_MDS_QC` 的原始 FLUXNET 半小时或小时 CSV 运行：

```bash
python -m fluxnet_clm_forcing prepare-co2 \
  --met-root output/US-UTV \
  --source data/US-UTV_FULLSET_HH.csv \
  --output-dir output/Fluxnet_CO2
```

每站输出一个 `<站点ID>.nc`。脚本逐小时核对 CO₂ 与原气象强迫的 UTC 无闰日时间轴，优先保留有效站点数据。缺测分钟使用按月中点线性插值的 NOAA 全球月均 CO₂ 补齐。变量 `co2_source` 标记实测、FLUXNET 补齐、NOAA 背景和混合来源。用 `--noaa-csv` 读取已保存的 NOAA CSV，可复用同一版背景资料。 [NOAA 全球 CO₂ 数据](https://gml.noaa.gov/ccgg/trends/gl_data.html)

批量处理时，`--met-root` 指向气象输出的站点父目录，`--source` 指向 FLUXNET Shuttle ZIP 所在目录。可用 `--site` 筛选站点，用 `--workers` 设置并行数。旧版 DATM 单独配置 CO₂ 数据流，按 `CO2 co2diag` 映射变量，并使用匹配的站点域文件。CO₂ 浓度单位为 `ppmv`。 [CTSM 历史 CO₂ 数据流示例](https://escomp.github.io/CTSM/release-clm5.0/users_guide/running-special-cases/Running-stand-alone-CLM-with-transient-historical-CO2-concentration.html)

CLM 读取该数据流时，需设置 `CLM_CO2_TYPE=diagnostic`，并使用兼容的碳交换配置，例如 `CCSM_BGC=CO2A`。用站点 CO₂ 数据流替换算例自动生成的 CO₂ 流，保留其他所需数据流，并使插值和映射数组与流顺序一致。输出采用小时区间起点标签、`offset=0` 和 `nearest` 取样。运行前检查生成的 namelist，并通过短试验核对模型实际读取的时变浓度。

## 数据与方法边界

`observations_hourly_qc0.csv.gz` 仅使用观测 QC=0 的记录。半小时来源要求一小时内两个样本都有效，小时来源要求该小时样本有效；水分由百分数除以 100 转为 m³/m³。缺测观测不填补。只有一个有效半小时的小时，应在后续模型评价中使用相同半小时的模型平均，不能直接与全小时平均比较。

`ZBOT` 是明确配置的共同参考高度，不代表完成了温湿风的高度校正。历史 UTV 使用 3.66 m 风速参考高度，而温度/湿度仪器记录为 2.21 m，需保留该差异。地表资料若取自原 CLM 网格，也保留网格植被和土壤组成的代表性差异。

循环年份优先选择气象实测比例较高的相邻两个完整 UTC 年；只有一个完整年时循环该年。这是本工作流的选择策略。自旋长度、加速分解设置、初始场与科学收敛判断属于后续 CLM 实验设计，不能由“输入完整”推断。

完整变量映射见 [英文首页](README.md#driver-mapping)，公式和参数见 [处理方法](docs/workflow.md)，模型接入见 [CLM 接入说明](docs/clm-integration.md)，历史脚本证据见 [来源记录](docs/provenance.md)。

该流程处理的是外部气象驱动与可复算的观测配对基础，不提供新的冻融物理方案，也不输出 SAFT 参数率定结果。

## 贡献者

- [Zhaoyu Dong（@THUdzy51）](https://github.com/THUdzy51) — 原始 FLUXNET 到 CLM 工作流及项目维护。
- [@wangtong5346](https://github.com/wangtong5346) — 逐小时 CO₂ 强迫工作流、站点与 NOAA 缺测补齐、来源和 QC 追踪、命令行接入、使用说明及回归测试，见 [PR #1](https://github.com/THUdzy51/fluxnet-clm-forcing/pull/1)。
