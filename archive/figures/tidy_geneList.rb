path = "work/output/summary.paperGraphs/Fig.senmayo-cellage-genage_enrichment/data.gene_list/"
output = nil
genes = []
std = ""
Dir[path + "*.ex0expCells_exLowCountCells.txt"].each do |f|
  path1 = path + File.basename(f, ".txt") + "/"
  File.open(f).each do |l|
    if l =~ /:$/
      if genes != []
puts genes.size
        output.puts genes
        output.close
      end
      genes = []
      std = l.split("/")[8]
      if std == "16.human_peripheralBlood" or std == "HCA.human_normal+disease.TCellsHumanCentralNervousSystem" or std == "15.mouse_HeterochronicParabiosis"
        std = std + ":" + l.split("/")[10]
      end
      path2 = path1 + std
      Dir.mkdir(path2) unless Dir.exist? path2
      t_ct = l.chomp.split(":").first.split("/").last
puts path2
puts t_ct
      output = File.new(path2 + "/" + t_ct + ".txt", "w")
    elsif l =~ /^$/
      next
    else
      g = l.chomp.sub(".txt", "")
      genes << g
    end
  end
end
puts genes.size
output.puts genes
output.close


