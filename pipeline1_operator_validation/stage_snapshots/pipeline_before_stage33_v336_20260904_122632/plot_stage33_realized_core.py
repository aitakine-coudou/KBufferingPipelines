import argparse,json
from stage33.config import Stage33Config
from stage33.realized_plots import plot_realized_core
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);a=ap.parse_args();print(json.dumps(plot_realized_core(Stage33Config.load(a.config)),indent=2,default=str))
