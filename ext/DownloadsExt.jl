module DownloadsExt

using CrystalStructures, Downloads
using CrystalStructures: COD

CrystalStructures.read_crystal(entry::COD) = parse_crystal(String(take!(Downloads.download(CrystalStructures.url(entry), IOBuffer()))), CIF())

end
