
    $.get("data/Al.lammpstrj",
        function (data){
                var m = viewer.addModel(data, "lammpstrj");	
                viewer.setStyle({},{sphere:{radius:0.8}});
                viewer.zoomTo();
                viewer.animate({loop:"forward",reps:1});
                viewer.render();
        });

