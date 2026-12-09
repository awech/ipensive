"""
Created on 30-Mar-2022
Modified on 3-Jul-2025
@author: awech
"""

import logging
import argparse
import sys
import pandas as pd
from tqdm import tqdm
from concurrent.futures import ProcessPoolExecutor, as_completed
from obspy import UTCDateTime as utc
from ipensive.array_processing import process_array
from ipensive import ipensive_utils as utils


def parse_args():
    """
    Parse command-line arguments for the script.
    
    Returns:
        argparse.Namespace: Parsed arguments.
    """
    parser = argparse.ArgumentParser(
        epilog="e.g.: ipensive-backfill -c <filename.yml> -s 202201010000 -e 202201020000"
    )

    parser.add_argument(
        "-c",
        "--config",
        type=str,
        help="Path to the config file (yml). If not specified, the default config will be used.",
        default=utils.get_config_file(),
    )
    parser.add_argument(
        "-s",
        "--starttime",
        type=str,
        help="Start time in UTC: YYYYMMDDHHMM",
        required=False,
    )
    parser.add_argument(
        "-e",
        "--endtime",
        type=str,
        help="End time in UTC: YYYYMMDDHHMM",
        required=False,
    )
    parser.add_argument(
        "-dt",
        "--duration",
        type=str,
        help="Duration in hours (\"h\") days (\"d\") before present to process (e.g. -dt 3h)",
        required=False,
    )
    parser.add_argument(
        "-o",
        "--overwrite",
        action="store_true",
        help="Overwrite existing output files. Default is False",
    )
    parser.add_argument(
        "-np",
        "--no-plot",
        action="store_true",
        help="Don't plot results. (e.g., if you just want to write out the CSV files)",
    )
    parser.add_argument(
        "-a",
        "--arrays",
        type=str,
        help="Comma-separated list of arrays to process (use _ for arrays with spaces).",
    )
    parser.add_argument(
        "-w",
        "--workers",
        type=int,
        default=1,
        help="Number of parallel worker processes. Default is 1 (serial). "
             "Values > 1 require DB_FILE in the config (SQLite handles concurrent writes).",
    )
    parser.add_argument(
        "-l", "--log", help="Specify log output file"
    )

    return parser.parse_args()


def window_is_done(t, array_name, config, overwrite):
    """
    Decide whether a 10-minute window can be skipped.

    - overwrite (-o): never skip.
    - DB_FILE set: the database must hold the expected number of rows for this array in
      (t - DURATION, t] (see utils.expected_db_rows). If plots are being made (no -np), the
      .png must exist as well.
    - No DB_FILE: the .png's existence decides (the original behavior).
    """
    if overwrite:
        return False
    png_done = utils.get_pngfile_path(t, array_name, config).exists()
    if not config.get("DB_FILE"):
        return png_done
    params = config[array_name]
    expected = utils.expected_db_rows(params)
    db_done = utils.count_db_rows(config["DB_FILE"], array_name, utc(t), params["DURATION"]) >= expected
    return db_done and png_done if config["plot"] else db_done


_WORKER_CONFIG = None


def _init_worker(config_file, plot, log_file):
    """Load the config once per worker process (clients are not picklable)."""
    global _WORKER_CONFIG
    _WORKER_CONFIG = utils.load_ipensive_config(config_file)
    _WORKER_CONFIG["plot"] = plot
    utils.setup_logging(utc.utcnow(), _WORKER_CONFIG, arg_opt=log_file)


def _process_task(t, array_name):
    """Process one array/time window in a worker. Returns (t, array_name, error or None)."""
    try:
        process_array(_WORKER_CONFIG, array_name, utc(t))
    except Exception as ex:
        return t, array_name, str(ex)
    return t, array_name, None


def run_backpopulate(config, T1, T2, OVERWRITE, ARRAYS, my_log, workers=1, config_file=None, log_file=None):
    """
    Run the back population process for the specified time window and arrays.

    Args:
        config (dict): Configuration dictionary.
        T1 (str): Start time in UTC.
        T2 (str): End time in UTC.
        OVERWRITE (bool): Flag to overwrite existing files.
        ARRAYS (list): List of arrays to process.
        workers (int): Number of parallel processes (1 = serial).
        config_file (str): Path to the ipensive config (workers reload it).
        log_file (str): Log file name passed on to workers.
    """

    if workers > 1 and not config.get("DB_FILE") and config.get("OUT_ASCII_DIR"):
        raise ValueError(
            "Parallel processing (-w > 1) needs DB_FILE in the config. "
            "Concurrent workers would overwrite each other's daily ASCII files."
        )

    t1 = utc(T1) + config["DURATION"]
    array_list = ARRAYS if len(ARRAYS) > 0 else config["array_list"]
    tasks = []
    for t in pd.date_range(T2, t1.strftime("%Y%m%d%H%M"), freq="-10min"):
        for array_name in array_list:
            if window_is_done(t, array_name, config, OVERWRITE):
                my_log.info(f"{t} Output exists. No overwrite. Skip {array_name}")
            else:
                tasks.append((t, array_name))

    if workers > 1:
        my_log.info(f"Processing {len(tasks)} windows with {workers} workers")
        with ProcessPoolExecutor(
            max_workers=workers,
            initializer=_init_worker,
            initargs=(config_file, config["plot"], log_file),
        ) as pool:
            futures = [pool.submit(_process_task, t, a) for t, a in tasks]
            for fut in tqdm(as_completed(futures), total=len(futures), desc="Windows",
                            file=sys.__stderr__, dynamic_ncols=True):
                t, array_name, err = fut.result()
                if err:
                    my_log.error(f"Error processing {array_name} {t}: {err}")
                else:
                    my_log.info(f"Done {array_name} {t}")
    else:
        for t, array_name in tqdm(tasks, desc="Windows", file=sys.__stderr__, dynamic_ncols=True):
            my_log.info(t)
            try:
                process_array(config, array_name, utc(t))
            except Exception as ex:
                my_log.error(f"Error processing {array_name}: {ex}")
            my_log.info("\n")

    my_log.info("Back population complete.")
    my_log.info("Writing .html file")
    utils.write_html(config)


def main():
    """
    Main entry point for the back population script.
    """

    args = parse_args()  # Parse command-line arguments
    ipensive_config_file = args.config
    config = utils.load_ipensive_config(ipensive_config_file)
    config["plot"] = not args.no_plot

    if args.arrays is not None:
        ARRAYS = list(args.arrays.replace("_"," ").split(","))
    else:
        ARRAYS = []

    utils.setup_logging(utc.utcnow(), config, arg_opt=args.log)
    my_log = logging.getLogger(__name__)
    for f in config["array_config_files"]:
        my_log.info(f"Array config: {f}")
    for key, value in args.__dict__.items():
        if key in ["starttime", "endtime"]:
            if value is not None:
                value = utc(value).strftime("%Y-%m-%d %H:%M:%S")
        my_log.info(f"{key}: {value}")
    my_log.info("\n")

    if args.starttime is not None and args.endtime is not None:
        T1 = args.starttime
        T2 = args.endtime
        if utc(T1) > utc(T2):
            raise ValueError("Start time must be before end time.")
    elif args.duration is not None:
        duration_value = args.duration[:-1]
        if args.duration.endswith("h"):
            dt = pd.Timedelta(hours=int(duration_value))
        elif args.duration.endswith("d"):
            dt = pd.Timedelta(days=int(duration_value))
        else:
            raise ValueError("Invalid duration format. Use 'h' for hours or 'd' for days.")

        if args.starttime is not None:
            T1 = utc(args.starttime)
            T2 = T1 + dt
        elif args.endtime is not None:
            T2 = utc(args.endtime)
            T1 = T2 - dt
        else:
            T2 = utc.utcnow()
            T1 = T2 - dt
            my_log.info(f"No start or end time specified. Using current time {T2.strftime('%Y-%m-%d %H:%M:%S')} as end time")

    if "T1" not in locals() and "T2" not in locals():
        raise ValueError("Must define start (-s) and end (-e) times, or one start/end with a duration (-dt)")

    date_fmt = "%Y%m%d%H%M"
    T1 = utc(T1).strftime(date_fmt)[:-1] + "0"
    T2 = utc(T2).strftime(date_fmt)[:-1] + "0"

    run_backpopulate(config, T1, T2, args.overwrite, ARRAYS, my_log,
                     workers=args.workers, config_file=ipensive_config_file, log_file=args.log)


if __name__ == '__main__':
    main()