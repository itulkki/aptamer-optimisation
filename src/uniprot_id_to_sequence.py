import requests
import json
import sys

class InvalidResponse(Exception):
    def __init__(self, *args):
        super().__init__(*args)

def uniprot_id_to_sequence(uniprot_id: str) -> str:
    with requests.get(f'https://rest.uniprot.org/uniprotkb/{uniprot_id}?format=json') as res:
        res.raise_for_status()
        data = json.loads(res.text)
        if 'sequence' not in data or 'value' not in data['sequence'] or not isinstance(data['sequence']['value'], str):
            raise InvalidResponse(res.text)
        return data['sequence']['value']

def ask_sequence(uniprot_ids: list[str]):
    print(f'failed to find a sequence for {", ".join(uniprot_ids)}')
    sequence = input('enter a sequence to use or leave empty to skip: ').strip()
    if len(sequence) == 0:
        return ('', '')
    id = input('enter an id for the sequence or leave empty to skip: ').strip()
    if len(id) == 0:
        return ('', '')
    return (id, sequence)

def get_sequence(uniprot_ids: list[str], ask_input_on_failure = True):
    for id in uniprot_ids:
        print(f'requesting {id}')
        try:
            return (id, uniprot_id_to_sequence(id))
        except InvalidResponse as err:
            print(err, file=sys.stderr)
    if ask_input_on_failure:
        return ask_sequence(uniprot_ids)
    return ('', '')

def help():
    print(f'syntax: {__file__} <input file> <output file>')

def process_input_file(input_path: str, output_path: str):
    input = None
    output = None
    try:
        input = open(input_path, 'r')
        output = open(output_path, 'w')
        first = True
        while True:
            line = input.readline().strip()
            if len(line) == 0:
                break
            print(line)
            id, sequence = get_sequence(line.split(';'))
            if len(id) == 0:
                print('skipping')
                continue
            print(id, sequence)
            if first:
                first = False
            else:
                output.write('\n')
            output.write(f'{id} {sequence}')
    except Exception as err:
        print(err, file=sys.stderr)
    finally:
        if input is not None:
            input.close()
        if output is not None:
            output.close()

def main(args: list[str]):
    if len(args) != 3 or args[1] == '--help' or args[1] == '-h':
        help()
        exit()
    process_input_file(args[1], args[2])

if __name__ == '__main__':
    main(sys.argv)
