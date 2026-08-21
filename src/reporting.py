from datetime import datetime
import sys

def get_timestamp():
    return datetime.now().strftime('%Y-%m-%d-%H-%M-%S-%f_%z')

file = f'report_{get_timestamp()}.txt'

def set_report_file(file_path: str):
    global file
    file = file_path

def report(*values: object, sep = ' '):
    text = f'{get_timestamp()}\n{sep.join(str(v) for v in values)}\n\n'
    sys.stdout.write('reporting: ')
    sys.stdout.write(text)
    with open(file, 'a') as f:
        f.write(text)
