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
