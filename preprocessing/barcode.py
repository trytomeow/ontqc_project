import re

def extract_barcode(id, desc):
    match = re.search(r"barcode=(barcode\d{2})", desc)
    barcode = match.group(1) if match else None
    if barcode:
        # print(f"{id}: {barcode}")
        pass
    else:
        # print(f"{id}: unclassified")
        barcode='unclassifed'
    return barcode

if __name__ == '__main__':
    id = 'abc'
    desc ='abc barcode=barcode01'
    desc_un = 'abc barcode=barcode'
    desc_no = 'acb no barcode'

    print("barcode:", extract_barcode(id, desc))
    print("barcode:", extract_barcode(id, desc_un))
    print("barcode:", extract_barcode(id, desc_no))