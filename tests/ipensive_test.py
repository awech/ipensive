# pip install pytest
# pip install coverage
# To test: `pytest -v --disable-warnings`
# -v for verbose
# --disable-warnings (does what it says)
# To check coverage:
# `coverage run -m pytest` to collect coverage data
# `coverage html -d ~/Desktop/test_html` to generate HTML report

import os
from pathlib import Path
from ipensive import ipensive_utils as utils
from ipensive import data_utils, metadata_utils, plotting_utils
from ipensive import array_processing as ap


IPENSIVE_CONFIG_PATH = Path("config/ipensive_config.yml")
ARRAYS_CONFIG_PATH = Path("config/arrays_config.yml")

T0 = "2025-08-19 20:30"
ARRAY = "Kenai"

import ssl
ssl._create_default_https_context = ssl._create_unverified_context


def test_parse_args_defaults(monkeypatch):
    # Patch sys.argv
    import sys
    monkeypatch.setattr(sys, 'argv', ['array_processing.py'])
    args = ap.parse_args()
    assert hasattr(args, 'config')


def test_starttime(monkeypatch):
    import sys
    from obspy import UTCDateTime

    T1 = UTCDateTime(T0).strftime("%Y%m%d%H%M")

    monkeypatch.setattr(sys, 'argv', ['array_processing.py', '--time', T1])
    args = ap.parse_args()

    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)    
    T1, delay = ap.get_starttime(config, args)

    assert T0 == UTCDateTime(T1)


def test_ipensive_logger_output(monkeypatch, tmp_path, caplog):
    import sys
    import logging

    monkeypatch.setattr(sys, 'argv', ['array_processing.py'])
    args = ap.parse_args()

    monkeypatch.setenv("FROMCRON", "yep")
    
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    config["LOGS_DIR"] = tmp_path
    T0, delay = ap.get_starttime(config, args)

    utils.setup_logging(T0, config)
    logger = logging.getLogger("ipensive")
    test_message = "Logger output test message"
    with caplog.at_level(logging.INFO, logger="ipensive"):
        logger.info(test_message)
    assert any(test_message in m for m in caplog.messages)

    assert os.path.exists(tmp_path / T0.strftime("%Y") / T0.strftime("%Y-%m"))


def test_load_config_and_arrays():
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    assert 'NETWORKS' in config
    assert 'array_list' in config
    assert isinstance(config['array_list'], list)
    assert 'OUT_WEB_DIR' in config
    assert 'OUT_ASCII_DIR' in config
    assert 'LOGS_DIR' in config
    # Check that arrays from arrays_config are present
    for net in config['NETWORKS']:
        for arr in config['NETWORKS'][net]:
            assert arr in config


def test_env_variable_load_config(monkeypatch, tmp_path):
    import shutil
    from pathlib import Path

    env_ipensive_file = str(tmp_path / "ipensive_config_env.yml")
    env_array_file = str(tmp_path / "arrays_config_env.yml")
    shutil.copy(IPENSIVE_CONFIG_PATH, env_ipensive_file)
    shutil.copy(ARRAYS_CONFIG_PATH, env_array_file)

    monkeypatch.setenv("IPENSIVE_CONFIG", env_ipensive_file)
    monkeypatch.setenv("ARRAYS_CONFIG", env_array_file)

    ipensive_config_file = utils.get_config_file()
    config2 = utils.load_ipensive_config(ipensive_config_file)

    assert str(ipensive_config_file) == env_ipensive_file
    assert Path(config2["array_config_files"][0]) == Path(env_array_file)


def test_get_pngfile_path():
    from pandas import Timestamp
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    t = Timestamp("2024-01-01T12:00:00")
    arr = config['array_list'][0]
    path = utils.get_pngfile_path(t, arr, config)
    assert str(path).endswith('.png')


def test_get_obspy_client_fdsn():
    # Minimal config for FDSN
    conf = {'CLIENT_TYPE': 'fdsn', 'HOSTNAME': 'earthscope', 'TIMEOUT': 5}
    client = utils.get_obspy_client(conf)
    assert hasattr(client, 'get_waveforms')


def test_update_metadata(tmp_path):
    from obspy import read
    
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    config["STATION_XML"] = tmp_path / "station.xml"

    st = read("tests/test_raw.mseed")
    assert metadata_utils.check_FDSN(st[0], config[ARRAY]["CLIENT"])

    metadata_utils.update_stationXML(config)
    assert config["STATION_XML"].exists()


def test_data_and_preprocessing():

    from obspy import read
    from obspy import UTCDateTime as utc
    from numpy.testing import assert_allclose


    config_file = utils.get_config_file()
    config = utils.load_ipensive_config(config_file)
    array_params = config[ARRAY]

    t1 = utc(T0) - array_params["DURATION"]
    t2 = utc(T0)

    T1 = t1 - array_params["TAPER"]  # Extended start time for tapering
    T2 = t2 + array_params["WINDOW_LENGTH"] + array_params["TAPER"]  # Exte

    st = data_utils.grab_data(array_params["CLIENT"], array_params["NSLC"], T1, T2)
    ST = read("tests/test_raw.mseed")

    for tr in st:
        TR = ST.select(id=tr.id)[0]
        assert_allclose(tr.data, TR.data, atol=1e-5, rtol=1e-8)

    st = data_utils.preprocess_data(st, t1, t2, array_params)
    _, skip_chans = data_utils.QC_data(st, array_params)
    st, *_ = metadata_utils.add_coordinates(st, config, ARRAY, skip_chans)
    st = metadata_utils.remove_gain(st, array_params)
    ST = read("tests/test_preprocessed.mseed")

    for tr in st:
        TR = ST.select(id=tr.id)[0]
        assert_allclose(tr.data, TR.data, atol=1e-9, rtol=1e-12)


def test_write_html(tmp_path):

    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    # Set a temporary output directory for HTML
    config['OUT_WEB_DIR'] = tmp_path
    # Add required keys for template rendering if missing
    if 'EXTRA_LINKS' not in config:
        config['EXTRA_LINKS'] = []

    # Run write_html
    utils.write_html(config)
    # Check that the HTML file was created
    html_file = config['OUT_WEB_DIR'] / 'index.html'
    assert html_file.exists()
    with open(html_file) as f:
        content = f.read()
    assert '<html' in content or 'DOCTYPE html' in content or 'body' in content


def test_write_data_files(tmp_path):
    import pandas as pd
    from obspy import UTCDateTime, read
    from matplotlib.dates import date2num
    
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    config['OUT_ASCII_DIR'] = tmp_path / "ascii"
    config['OUT_VALVE_DIR'] = tmp_path / "valve"

    DF = pd.read_csv("tests/test_results.csv")
    # Convert ISO time strings back to matplotlib date floats (as write_data_files expects)
    DF["Time"] = date2num(pd.to_datetime(DF["Time"]))
    st = read("tests/test_preprocessed.mseed")
    utils.write_data_files(UTCDateTime(T0), st, DF, config)

    # Check files exist
    found = list(tmp_path.rglob('*.txt'))
    assert len(found) == 2
    for f in found:
        df = pd.read_csv(f, sep=None, engine='python')
        assert not df.empty


def test_LTS_and_image_output(tmp_path):
    from obspy import read
    from obspy import UTCDateTime as utc
    from pandas import read_csv
    from pandas.testing import assert_frame_equal

    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    config['OUT_WEB_DIR'] = tmp_path

    t2 = utc(T0)
    array_params = config[ARRAY]
    skip_chans = []
    st = read("tests/test_preprocessed.mseed")

    st, lat_list, lon_list = metadata_utils.add_coordinates(st, config, ARRAY, skip_chans)
    array_params = utils.get_target_backazimuth(st, array_params)
    test_df, lts_dict = ap.do_LTS(st, array_params, lat_list, lon_list, skip_chans)

    expected_df = read_csv("tests/test_results.csv")

    # Convert matplotlib date floats in test_df to ISO strings to match baseline CSV format
    from matplotlib.dates import num2date
    test_time_strings = [num2date(ti).strftime('%Y-%m-%dT%H:%M:%S') for ti in test_df["Time"]]
    compare_df = test_df.copy()
    compare_df["Time"] = test_time_strings

    assert_frame_equal(expected_df, compare_df.round(7), rtol=1.5e-5)

    utils.web_folders(t2, config, array_params)
    for plotsize in ["big", "thumbnail"]:
        fig = plotting_utils.plot_results(
            t2, st, test_df, lts_dict, skip_chans, array_params, plotsize
        )
        plotting_utils.save_figure(fig, config, array_params, t2, plotsize)

    # Check that the big image file was created
    image_files = list(tmp_path.rglob('*0.png'))
    assert len(image_files) > 0
    for f in image_files:
        assert f.exists()

    # Check that the thumbnail image created
    image_files = list(tmp_path.rglob('*_thumb.png'))
    assert len(image_files) > 0
    for f in image_files:
        assert f.exists()


def test_array_processing(tmp_path):
    from obspy import UTCDateTime as utc
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)

    config['OUT_ASCII_DIR'] = tmp_path / "ascii"
    config['OUT_VALVE_DIR'] = tmp_path / "valve"
    config['OUT_WEB_DIR'] = tmp_path / "web"

    config["plot"] = True

    fig = None
    fig = ap.process_array(config, ARRAY, utc(T0), return_figure=True)

    assert fig is not None

    image_files = list(tmp_path.rglob('*.png'))
    assert len(image_files) == 0


def test_manual_metadata(tmp_path):
    from obspy import UTCDateTime as utc
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)

    config['OUT_ASCII_DIR'] = tmp_path / "ascii"
    config['OUT_VALVE_DIR'] = tmp_path / "valve"
    config['OUT_WEB_DIR'] = tmp_path / "web"

    config["plot"] = True

    ap.process_array(config, "Wake Island South", utc(T0), return_figure=False)

    image_files = list(tmp_path.rglob('*.png'))
    assert len(image_files) == 2


def test_multiple_array_configs(tmp_path):
    
    config1 = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    IPENSIVE_CONFIG_PATH2 = Path("example_2/config/ipensive_config.yml")
    config2 = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH2)

    assert config1.keys() == config2.keys()

    for arr in config1['array_list']:
        assert arr in config2['array_list']
        assert config1[arr]["STATION_XML"] != config2[arr]["STATION_XML"]
        assert config1[arr]["TARGETS_FILE"] != config2[arr]["TARGETS_FILE"]

    assert len(config1["array_config_files"]) == 1
    assert len(config2["array_config_files"]) == 2


########## SQLite output and parallel backfill ##########

def _synthetic_results(t2, n=40, step=15, array=ARRAY, nan_at=None):
    """Window-center results for the 10 minutes ending at t2 (matplotlib date floats)."""
    import numpy as np
    import pandas as pd
    from matplotlib.dates import date2num
    times = [(t2 - 600 + step * (i + 1)).datetime for i in range(n)]
    pressure = np.full(n, 1.23456)
    if nan_at is not None:
        pressure[nan_at] = np.nan
    return pd.DataFrame({
        "Time": date2num(times),
        "Array": array,
        "Azimuth": np.linspace(-170, 170, n),
        "Velocity": 340.123,
        "MCCM": 0.8123,
        "Pressure": pressure,
        "Sigma_tau": 0.1,
        "Vel_err": 1.0,
        "Baz_err": 2.0,
    })


def _db_config(tmp_path):
    return {"DB_FILE": tmp_path / "sub" / "ipensive.sqlite", ARRAY: {"DURATION": 600}}


def _write_window(args):
    """Worker for the concurrency test (must be importable by spawned processes)."""
    from obspy import UTCDateTime as utc
    db_file, k = args
    t2 = utc("2026-04-19 00:00:00") + 600 * (k + 1)
    config = {"DB_FILE": db_file, ARRAY: {"DURATION": 600}}
    df = _synthetic_results(t2)
    utils.write_data_files(t2, None, df, config)
    return k


def test_expected_db_rows():
    f = utils.expected_db_rows
    assert f({"WINDOW_LENGTH": 30, "OVERLAP": 15, "DURATION": 600}) == 40
    assert f({"WINDOW_LENGTH": 30, "OVERLAP": 0, "DURATION": 600}) == 20
    assert f({"WINDOW_LENGTH": 60, "OVERLAP": 30, "DURATION": 600}) == 20


def test_load_config_db_file(tmp_path):
    import yaml
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    assert "DB_FILE" not in config  # optional, off by default
    with open(IPENSIVE_CONFIG_PATH) as f:
        cfg = yaml.safe_load(f)
    cfg["DB_FILE"] = str(tmp_path / "x.sqlite")
    cfg["ARRAYS_CONFIG"] = str(ARRAYS_CONFIG_PATH.resolve())
    for key in ["STATION_XML", "TARGETS_FILE"]:
        cfg[key] = str(Path(cfg[key]).resolve())
    new_config = tmp_path / "ipensive_config.yml"
    new_config.write_text(yaml.safe_dump(cfg))
    config = utils.load_ipensive_config(new_config)
    assert config["DB_FILE"] == tmp_path / "x.sqlite"


def test_write_sqlite_basic(tmp_path):
    from obspy import UTCDateTime as utc
    t2 = utc(T0)
    config = _db_config(tmp_path)
    df = _synthetic_results(t2, nan_at=3)
    utils.write_data_files(t2, None, df, config)  # converts Time to strings, then writes
    assert config["DB_FILE"].exists()  # parent directory was created
    conn = utils.connect_db(config["DB_FILE"])
    n, first, last, amin, amax, n_null = conn.execute(
        "SELECT COUNT(*), MIN(Time), MAX(Time), MIN(Azimuth), MAX(Azimuth), SUM(Pressure IS NULL) "
        "FROM detections"
    ).fetchone()
    assert n == 40
    assert first == "2025-08-19 20:20:15" and last == "2025-08-19 20:30:00"  # rounded, not truncated
    assert 0 <= amin and amax < 360  # negative azimuths wrapped
    assert n_null == 1  # NaN stored as NULL
    assert conn.execute("PRAGMA journal_mode").fetchone()[0] == "wal"
    conn.close()


def test_write_sqlite_rewrite_replaces_window(tmp_path):
    from obspy import UTCDateTime as utc
    t2 = utc(T0)
    config = _db_config(tmp_path)
    utils.write_data_files(t2, None, _synthetic_results(t2), config)
    # An adjacent window must be left alone
    utils.write_data_files(t2 + 600, None, _synthetic_results(t2 + 600), config)
    # Reprocess the first window with changed values and fewer rows
    df = _synthetic_results(t2, n=30)
    df["Velocity"] = 111.0
    utils.write_data_files(t2, None, df, config)
    conn = utils.connect_db(config["DB_FILE"])
    assert conn.execute("SELECT COUNT(*) FROM detections").fetchone()[0] == 30 + 40
    assert utils.count_db_rows(config["DB_FILE"], ARRAY, t2, 600) == 30
    assert utils.count_db_rows(config["DB_FILE"], ARRAY, t2 + 600, 600) == 40
    assert conn.execute("SELECT DISTINCT Velocity FROM detections WHERE Time <= '2025-08-19 20:30:00'").fetchall() == [(111.0,)]
    conn.close()


def test_write_sqlite_drops_rows_after_t2(tmp_path):
    from obspy import UTCDateTime as utc
    t2 = utc(T0)
    config = _db_config(tmp_path)
    utils.write_data_files(t2, None, _synthetic_results(t2, n=41), config)  # 41st center is t2 + 15 s
    assert utils.count_db_rows(config["DB_FILE"], ARRAY, t2, 600) == 40
    assert utils.count_db_rows(config["DB_FILE"], ARRAY, t2 + 600, 600) == 0


def test_count_db_rows_no_database(tmp_path):
    from obspy import UTCDateTime as utc
    db = tmp_path / "missing.sqlite"
    assert utils.count_db_rows(db, ARRAY, utc(T0), 600) == 0
    assert not db.exists()  # counting must not create the file


def test_sqlite_row_count_matches_processing(tmp_path):
    """Real LTS output on the test stream yields exactly `expected_db_rows` stored rows."""
    from obspy import read, UTCDateTime as utc
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    config["DB_FILE"] = tmp_path / "ipensive.sqlite"
    config["OUT_ASCII_DIR"] = tmp_path / "ascii"  # keep test output out of the repo
    config.pop("OUT_VALVE_DIR", None)
    t2 = utc(T0)
    array_params = config[ARRAY]
    st = read("tests/test_preprocessed.mseed")
    st, lat_list, lon_list = metadata_utils.add_coordinates(st, config, ARRAY, [])
    df, _ = ap.do_LTS(st, array_params, lat_list, lon_list, [])
    assert len(df) == 41  # one window center falls after t2 and is dropped on write
    utils.write_data_files(t2, st, df, config)
    n = utils.count_db_rows(config["DB_FILE"], ARRAY, t2, array_params["DURATION"])
    assert n == utils.expected_db_rows(array_params) == 40


def test_write_data_files_all_outputs_agree(tmp_path):
    """SQLite and ascii outputs hold the same rows, and the input dataframe is not corrupted."""
    import pandas as pd
    from obspy import UTCDateTime as utc
    t2 = utc(T0)
    config = _db_config(tmp_path)
    config["OUT_ASCII_DIR"] = tmp_path / "ascii"
    config[ARRAY]["DURATION"] = 600
    utils.write_data_files(t2, None, _synthetic_results(t2), config)
    ascii_file = next((tmp_path / "ascii").rglob("*.txt"))
    ascii_df = pd.read_csv(ascii_file, sep="\t")
    conn = utils.connect_db(config["DB_FILE"])
    db_df = pd.read_sql("SELECT * FROM detections ORDER BY Time", conn)
    conn.close()
    assert list(ascii_df["Time"]) == list(db_df["Time"])
    pd.testing.assert_frame_equal(ascii_df[db_df.columns], db_df, check_dtype=False)


def test_sqlite_concurrent_writers(tmp_path):
    from concurrent.futures import ProcessPoolExecutor
    from obspy import UTCDateTime as utc
    db_file = tmp_path / "ipensive.sqlite"
    n_windows = 24
    with ProcessPoolExecutor(max_workers=4) as pool:
        done = list(pool.map(_write_window, [(db_file, k) for k in range(n_windows)]))
    assert sorted(done) == list(range(n_windows))
    conn = utils.connect_db(db_file)
    assert conn.execute("SELECT COUNT(*) FROM detections").fetchone()[0] == 40 * n_windows
    assert conn.execute("SELECT COUNT(*) FROM (SELECT DISTINCT Array, Time FROM detections)").fetchone()[0] == 40 * n_windows
    conn.close()


def test_window_is_done(tmp_path):
    import pandas as pd
    from obspy import UTCDateTime as utc
    from ipensive.scripts.back_populate import window_is_done
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    config["OUT_WEB_DIR"] = tmp_path / "web"
    config["OUT_ASCII_DIR"] = tmp_path / "ascii"  # keep test output out of the repo
    config.pop("OUT_VALVE_DIR", None)
    t = pd.Timestamp(T0)
    t2 = utc(T0)
    png = utils.get_pngfile_path(t, ARRAY, config)

    # No DB_FILE: the png decides
    config["plot"] = True
    assert not window_is_done(t, ARRAY, config, overwrite=False)
    png.parent.mkdir(parents=True)
    png.touch()
    assert window_is_done(t, ARRAY, config, overwrite=False)
    assert not window_is_done(t, ARRAY, config, overwrite=True)

    # DB_FILE with plotting: the database rows AND the png are both required
    config["DB_FILE"] = tmp_path / "ipensive.sqlite"
    png.unlink()
    assert not window_is_done(t, ARRAY, config, overwrite=False)  # neither
    png.touch()
    assert not window_is_done(t, ARRAY, config, overwrite=False)  # png but no database rows
    utils.write_data_files(t2, None, _synthetic_results(t2, n=39), config)
    assert not window_is_done(t, ARRAY, config, overwrite=False)  # png, but incomplete rows
    utils.write_data_files(t2, None, _synthetic_results(t2, n=40), config)
    assert window_is_done(t, ARRAY, config, overwrite=False)  # png and complete rows
    assert not window_is_done(t, ARRAY, config, overwrite=True)
    png.unlink()
    assert not window_is_done(t, ARRAY, config, overwrite=False)  # rows but no png: replot

    # DB_FILE without plotting (-np): only the rows matter
    config["plot"] = False
    assert window_is_done(t, ARRAY, config, overwrite=False)
    assert not window_is_done(t, ARRAY, config, overwrite=True)
    utils.write_data_files(t2, None, _synthetic_results(t2, n=39), config)
    assert not window_is_done(t, ARRAY, config, overwrite=False)  # incomplete window
    config["DB_FILE"] = tmp_path / "other.sqlite"
    assert not window_is_done(t, ARRAY, config, overwrite=False)  # no database yet


def test_backfill_parallel_requires_db_file(tmp_path):
    import logging
    import pytest
    from ipensive.scripts.back_populate import run_backpopulate
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    config["plot"] = False
    config["OUT_ASCII_DIR"] = tmp_path / "ascii"
    config.pop("DB_FILE", None)
    with pytest.raises(ValueError, match="DB_FILE"):
        run_backpopulate(config, "202508192000", "202508192030", False, [ARRAY],
                         logging.getLogger("test"), workers=2)


def test_backfill_serial_and_parallel_skip_complete_windows(tmp_path, monkeypatch):
    """With every window already in the database nothing is submitted, serial or parallel."""
    import logging
    import pandas as pd
    from obspy import UTCDateTime as utc
    from ipensive.scripts import back_populate
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    config["plot"] = False
    config["OUT_WEB_DIR"] = tmp_path / "web"
    config["DB_FILE"] = tmp_path / "ipensive.sqlite"
    config.pop("OUT_ASCII_DIR", None)
    for t in pd.date_range("2025-08-19 20:20", "2025-08-19 20:30", freq="10min"):  # window end times
        utils.write_data_files(utc(t), None, _synthetic_results(utc(t)), config)

    calls = []
    monkeypatch.setattr(back_populate, "process_array", lambda *a, **k: calls.append(a))
    monkeypatch.setattr(back_populate.utils, "write_html", lambda config: None)
    for workers in (1, 2):
        back_populate.run_backpopulate(config, "202508192010", "202508192030", False, [ARRAY],
                                       logging.getLogger("test"), workers=workers,
                                       config_file=str(IPENSIVE_CONFIG_PATH))
    assert calls == []
    # Overwrite reprocesses every window (serial, so the monkeypatched function is used)
    back_populate.run_backpopulate(config, "202508192010", "202508192030", True, [ARRAY],
                                   logging.getLogger("test"), workers=1)
    # 2010-2030 covers two 10-minute windows (ending 20:20 and 20:30)
    assert len(calls) == 2


def test_write_data_files_does_not_modify_input(tmp_path):
    from obspy import UTCDateTime as utc
    t2 = utc(T0)
    config = _db_config(tmp_path)  # no OUT_ASCII_DIR: nothing else may rely on side effects
    df = _synthetic_results(t2)
    before = df.copy()
    utils.write_data_files(t2, None, df, config)
    import pandas as pd
    pd.testing.assert_frame_equal(df, before)


def test_prepare_plot_df():
    import pandas as pd
    from obspy import UTCDateTime as utc
    df = _synthetic_results(utc(T0))
    out = utils.prepare_plot_df(df)
    assert pd.api.types.is_datetime64_any_dtype(out["Time"])
    assert (out["Time"].dt.microsecond == 0).all()
    assert out["Time"].iloc[0] == pd.Timestamp("2025-08-19 20:20:15")
    assert out["Azimuth"].between(0, 360).all()
    assert (df["Azimuth"] < 0).any()  # input untouched


def test_plot_without_ascii_output(tmp_path):
    """Plots must not depend on write_ascii_file having modified the results dataframe."""
    from obspy import read, UTCDateTime as utc
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    config["OUT_WEB_DIR"] = tmp_path
    config["DB_FILE"] = tmp_path / "ipensive.sqlite"
    config.pop("OUT_ASCII_DIR", None)
    config.pop("OUT_VALVE_DIR", None)
    t2 = utc(T0)
    array_params = config[ARRAY]
    st = read("tests/test_preprocessed.mseed")
    st, lat_list, lon_list = metadata_utils.add_coordinates(st, config, ARRAY, [])
    array_params = utils.get_target_backazimuth(st, array_params)
    df, lts_dict = ap.do_LTS(st, array_params, lat_list, lon_list, [])
    utils.write_data_files(t2, st, df, config)
    fig = plotting_utils.plot_results(t2, st, utils.prepare_plot_df(df), lts_dict, [], array_params, "big")
    assert fig is not None


def test_get_pngfile_path_matches_saved_location(tmp_path):
    """The skip check must look where web_folders/save_figure put the png (zero-padded day of year)."""
    from pandas import Timestamp
    from obspy import UTCDateTime as utc
    config = utils.load_ipensive_config(IPENSIVE_CONFIG_PATH)
    config["OUT_WEB_DIR"] = tmp_path
    for date, doy in [("2024-01-01", "001"), ("2024-04-08", "099"), ("2024-05-22", "143")]:
        t = Timestamp(f"{date}T12:00:00")
        path = utils.get_pngfile_path(t, ARRAY, config)
        assert path.parent.name == doy
        utils.web_folders(utc(f"{date}T12:00:00"), config, config[ARRAY])
        assert path.parent.is_dir()  # same directory web_folders created


########## Merging data across UTC midnight (two day files) ##########

class _TwoPieceClient:
    """Fake client returning one channel as two traces, as an SDS archive does across midnight."""
    name = "fake"

    def __init__(self, offset_samples):
        self.offset_samples = offset_samples

    def get_waveforms(self, net, sta, loc, cha, t1, t2):
        import numpy as np
        from obspy import Stream, Trace, UTCDateTime as utc
        fs, dt = 250.0, 0.004
        n1, n2 = 1249, 158751
        start1 = utc("2026-05-22T23:59:55.003")
        end1 = start1 + (n1 - 1) * dt  # 23:59:59.995
        # offset_samples = 0: seamless. 0.5: the second day file is half a sample out of phase.
        start2 = end1 + dt * (1 + self.offset_samples)
        rng = np.random.default_rng(0)

        def piece(start, n):
            t = np.arange(n) * dt + (start - start1)
            # large DC offset (raw counts), 1 Hz signal, a little noise
            data = 1e6 + 1000 * np.sin(2 * np.pi * 1.0 * t) + rng.normal(0, 5, n)
            tr = Trace(data.astype("int32"))
            tr.stats.update({"network": net, "station": sta, "location": loc, "channel": cha,
                             "sampling_rate": fs, "starttime": start})
            return tr

        return Stream([piece(start1, n1), piece(start2, n2)])


def _has_masked(st):
    import numpy as np
    return any(np.ma.isMaskedArray(tr.data) for tr in st)


import pytest


@pytest.mark.parametrize("offset_samples", [0.0, 0.5])
def test_grab_data_across_midnight_no_masked_data(offset_samples):
    """Two day files, seamless or half a sample out of phase, must come back usable (no masked array)."""
    import numpy as np
    from obspy import UTCDateTime as utc
    client = _TwoPieceClient(offset_samples)
    st = data_utils.grab_data(client, ["IM.H11N1..EDH"], utc("2026-05-22T23:59:55"), utc("2026-05-23T00:10:35"))
    assert not _has_masked(st)
    npts = sum(tr.stats.npts for tr in st)
    assert 1249 + 158751 <= npts <= 1249 + 158751 + 1  # at most one interpolated sample added
    if len(st) == 1:
        # one trace: the join must not contain a jump (a zero fill would be ~1e6 counts)
        assert np.abs(np.diff(st[0].data.astype("float64"))).max() < 60


@pytest.mark.parametrize("offset_samples", [0.0, 0.5])
def test_preprocess_data_across_midnight_has_no_spike(offset_samples):
    import numpy as np
    from obspy import UTCDateTime as utc
    T1, T2 = utc("2026-05-22T23:59:55"), utc("2026-05-23T00:10:35")
    # keep a few seconds either side of the join (midnight) in the trimmed data
    t1, t2 = utc("2026-05-22T23:59:57"), utc("2026-05-23T00:10:00")
    midnight = utc("2026-05-23T00:00:00")
    st = data_utils.grab_data(_TwoPieceClient(offset_samples), ["IM.H11N1..EDH"], T1, T2)
    params = {"TAPER": 0.5, "FREQMIN": 10.0, "FREQMAX": 25.0, "WINDOW_LENGTH": 30}
    st = data_utils.preprocess_data(st, t1, t2, params)
    assert len(st) == 1 and not _has_masked(st)
    tr = st[0]
    assert np.isfinite(tr.data).all()
    away = tr.slice(midnight + 60, midnight + 300).data
    at_join = tr.slice(midnight - 0.5, midnight + 0.5).data
    assert len(at_join) > 100
    assert np.abs(at_join).max() < 10 * away.std()  # a zero fill would be ~1e6 counts
