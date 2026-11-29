import com.comsol.model.*;
import com.comsol.model.util.*;
import java.nio.file.*;
import java.util.*;

/** COMSOL 6.3: Gaussian single-pass bulk heating in a 3 at.% Er:YAG plate. */
public class ErYAGHeating {
  private static Path output;
  private static Model model;

  public static void main(String[] args) throws Exception {
    run();
  }

  public static Model run() throws Exception {
    output = Paths.get(System.getProperty("user.dir")).toAbsolutePath();
    model = ModelUtil.create("Model");
    model.modelPath(output.toString());
    model.label("ErYAG_3pct_normal_incidence.mph");
    parameters();
    geometryAndPhysics();
    operators();
    mesh("w/3");
    model.study().create("steady");
    model.study("steady").create("stat", "Stationary");
    model.study("steady").run();
    solutionDataset("steadyData", model.sol().tags()[0]);
    double[] coarse = metrics("steadyData");
    mesh("w/4");
    model.study("steady").run();
    double[] fine = metrics("steadyData");
    double convergence = Math.abs(fine[0] - coarse[0]) / (fine[0] - value("T0"));
    int refinement = 4;
    while (convergence > 0.02 && refinement < 7) {
      coarse = fine;
      refinement++;
      mesh("w/" + refinement);
      model.study("steady").run();
      fine = metrics("steadyData");
      convergence = Math.abs(fine[0] - coarse[0]) / (fine[0] - value("T0"));
    }
    if (convergence > 0.02) throw new IllegalStateException("Mesh convergence exceeded 2%.");
    double inputHeat = value("PheatExact");
    double balance = Math.abs(fine[2] - fine[3]) / fine[2];
    if (balance > 0.01 || Math.abs(fine[2]/inputHeat-1) > 0.01)
      throw new IllegalStateException("Heat source integration or steady energy balance failed.");

    // This independent zero-power solve checks boundary signs and the ambient reference.
    String originalPower = model.param().get("P");
    model.param().set("P", "0[W]");
    model.study("steady").run();
    double[] dark = metrics("steadyData");
    double darkError = Math.max(Math.abs(dark[0]-value("T0")), Math.abs(dark[1]-value("T0")));
    if (darkError > 1e-5) throw new IllegalStateException("Zero-power test failed.");
    model.param().set("P", originalPower);
    model.study("steady").run();
    fine = metrics("steadyData");

    model.study().create("transient");
    model.study("transient").create("time", "Transient");
    model.study("transient").feature("time").set("tlist", timeList(60));
    model.study("transient").feature("time").set("rtol", "1e-5");
    model.study("transient").createAutoSequences("all");
    String transientSolution = model.sol().tags()[model.sol().tags().length-1];
    // The default backward-Euler initialization advances the initial temperature.
    // This all-solid ODE has compatible initial values and needs no DAE correction.
    model.sol(transientSolution).feature("t1").set("consistent","off");
    model.sol(transientSolution).runAll();
    solutionDataset("timeData", transientSolution);
    double endTime = 60;
    double[] timeMetrics = metrics("timeData");
    while (Math.abs(timeMetrics[0]-fine[0])/(fine[0]-value("T0")) > 0.01 && endTime < 960) {
      endTime *= 2;
      model.study("transient").feature("time").set("tlist", timeList(endTime));
      model.sol(transientSolution).feature("t1").set("tlist",timeList(endTime));
      model.sol(transientSolution).runAll();
      timeMetrics = metrics("timeData");
    }
    if (Math.abs(timeMetrics[0]-fine[0])/(fine[0]-value("T0")) > 0.01)
      throw new IllegalStateException("Transient endpoint has not reached the specified tolerance.");
    exportHistory();
    exportValidation(coarse, fine, convergence, balance, darkError, endTime, timeMetrics);
    exportFields();
    plots(model.result().numerical("peak").getReal()[0][0]);
    model.result("temperature3D").run();
    model.save(output.resolve("ErYAG_3pct_normal_incidence.mph").toString());
    System.out.println("COMPLETE Tmax_K=" + fine[0] + " Q_W=" + fine[2]
                       + " energy_balance=" + balance + " mesh_change=" + convergence);
    return model;
  }

  private static double value(String name) { return model.param().evaluate(name); }

  private static void parameters() throws Exception {
    String[][] defaults = {
      {"Lx","10[mm]"},{"Ly","10[mm]"},{"Lz","1[mm]"},{"ErFraction","0.03"},
      {"lambdaPump","970[nm]"},{"P","5[W]"},{"w","0.15[mm]"},{"Rf","0.084"},
      {"xPump","0[mm]"},{"yPump","0[mm]"},
      {"thetaPump","0[deg]"},{"nYAG","1.82"},
      {"alpha","200[1/m]"},{"etaHeat","0.40"},{"kYAG","11[W/(m*K)]"},
      {"rhoYAG","4614[kg/m^3]"},{"cpYAG","590[J/(kg*K)]"},{"T0","293.15[K]"},
      {"hContact","2000[W/(m^2*K)]"},{"hAir","10[W/(m^2*K)]"}
    };
    for (String[] entry : defaults) model.param().set(entry[0], entry[1]);
    model.param().loadFile(output.resolve("parameters.txt").toString());
    for (String axis : new String[]{"x","y"}) {
      String half = "L"+axis+"/2";
      String pos = axis+"Pump";
      model.param().set("scale"+axis,"L"+axis+"/(2*sinh(3))");
      model.param().set("start"+axis,"asinh((-"+half+"-"+pos+")/scale"+axis+")");
      model.param().set("end"+axis,"asinh(("+half+"-"+pos+")/scale"+axis+")");
      model.param().set("capture"+axis,
        "(erf(sqrt(2)*("+half+"-"+pos+")/w)+erf(sqrt(2)*("+half+"+"+pos+")/w))/2");
      model.param().descr(pos,"Beam center, "+axis+" offset from entrance-face center (mm)");
      if (Math.abs(value(pos)) > value("L"+axis)/2)
        throw new IllegalArgumentException(pos+" must lie on the entrance face.");
    }
    if (!(Math.abs(value("thetaPump/1[deg]")) < 90 && value("nYAG") > 1))
      throw new IllegalArgumentException("Use -90[deg] < thetaPump < 90[deg] and nYAG > 1.");
    model.param().descr("thetaPump","External angle from the entrance-face normal, in degrees; positive tilts toward +x");
    model.param().set("betaPump","asin(sin(thetaPump)/nYAG)","Refracted angle inside the crystal");
    model.param().set("shiftX","Lz*tan(betaPump)","Signed optical-axis displacement at the rear plane");
    model.param().set("wxFace","w/cos(thetaPump)","Projected Gaussian radius along x on the entrance face");
    model.param().set("cosAir","cos(thetaPump)");
    model.param().set("cosYAG","cos(betaPump)");
    model.param().set("RsPump","((cosAir-nYAG*cosYAG)/(cosAir+nYAG*cosYAG))^2");
    model.param().set("RpPump","((nYAG*cosAir-cosYAG)/(nYAG*cosAir+cosYAG))^2");
    model.param().set("transPump","(1-Rf)*(1-(RsPump+RpPump)/2)/(1-((1-nYAG)/(1+nYAG))^2)",
                      "Unpolarized interface transmission normalized to the specified normal-incidence value");
    // Integrate over the overlap of the entrance aperture and the back-traced slice.
    String upper="(Lx/2-max(0[m],uRay*shiftX)-xPump)";
    String lower="(-Lx/2-min(0[m],uRay*shiftX)-xPump)";
    String capture="max(0,(erf(sqrt(2)*"+upper+"/wxFace)-erf(sqrt(2)*"+lower+"/wxFace))/2)";
    model.func().create("rayPower","Analytic");
    model.func("rayPower").set("funcname","rayPower");
    model.func("rayPower").set("args","uRay");
    model.func("rayPower").set("expr","exp(-alpha*Lz*uRay/cosYAG)*"+capture);
    // Integrate the surviving fraction over normalized depth with composite Simpson weights.
    int intervals=96;
    StringJoiner samples=new StringJoiner("+");
    for(int i=0;i<=intervals;i++) {
      int weight=(i==0 || i==intervals)?1:(i%2==0?2:4);
      samples.add(weight+"*rayPower("+i+"/"+intervals+")");
    }
    String oblique="alpha*Lz/cosYAG*("+samples+")/"+(3*intervals);
    model.param().set("PheatExact","etaHeat*transPump*P*capturey*if(thetaPump==0,(1-exp(-alpha*Lz))*capturex,"+oblique+")");
    model.param().set("rCore", "4*w");
    if (value("P") <= 0 || value("w") <= 0 || value("alpha") <= 0 ||
        value("etaHeat") <= 0 || value("etaHeat") > 1 ||
        value("Rf") < 0 || value("Rf") >= 1 ||
        value("rCore") >= Math.min(value("Lx"),value("Ly"))/2)
      throw new IllegalArgumentException("Check power, beam radius, absorption and heat fraction.");
    model.param().descr("lambdaPump", "Pump wavelength label; alpha must match this wavelength.");
    model.param().descr("alpha", "Estimated effective absorption at 970 nm; calibrate experimentally.");
    model.param().descr("etaHeat", "Scenario heat fraction of absorbed power; calibrate experimentally.");
    model.param().descr("ErFraction", "Er fraction of Y sites; material constants and alpha describe 3 at.%.");
  }

  private static void geometryAndPhysics() {
    model.component().create("comp1", true);
    model.component("comp1").geom().create("geom1", 3);
    model.component("comp1").geom("geom1").lengthUnit("m");
    // Clip the mesh-refinement cylinder even when the beam is on a side or corner.
    for (String tag : new String[]{"plate","clipBox"}) {
      model.component("comp1").geom("geom1").create(tag,"Block");
      model.component("comp1").geom("geom1").feature(tag).set("size",new String[]{"Lx","Ly","Lz"});
      model.component("comp1").geom("geom1").feature(tag).set("pos",new String[]{"-Lx/2","-Ly/2","0"});
    }
    // Bound the refined corridor in y even for a very wide grazing-incidence footprint.
    model.component("comp1").geom("geom1").feature("clipBox").set("pos",new String[]{
        "-Lx/2","max(-Ly/2,yPump-1.1*rCore)","0"});
    model.component("comp1").geom("geom1").feature("clipBox").set("size",new String[]{
        "Lx","min(Ly/2,yPump+1.1*rCore)-max(-Ly/2,yPump-1.1*rCore)","Lz"});
    model.component("comp1").geom("geom1").create("beam", "Cylinder");
    model.component("comp1").geom("geom1").feature("beam").set("r","min(4*wxFace+abs(shiftX)/2,Lx+Ly+abs(shiftX))");
    model.component("comp1").geom("geom1").feature("beam").set("h", "Lz");
    model.component("comp1").geom("geom1").feature("beam").set("pos",new String[]{"xPump+shiftX/2","yPump","0"});
    model.component("comp1").geom("geom1").create("core","Intersection");
    model.component("comp1").geom("geom1").feature("core").selection("input").set(new String[]{"clipBox","beam"});
    model.component("comp1").geom("geom1").feature("core").set("selresult",true);
    model.component("comp1").geom("geom1").run();
    box("front", "-Lx/2-1e-9", "Lx/2+1e-9","-Ly/2-1e-9","Ly/2+1e-9","-1e-9","1e-9");
    box("back", "-Lx/2-1e-9", "Lx/2+1e-9","-Ly/2-1e-9","Ly/2+1e-9","Lz-1e-9","Lz+1e-9");
    box("left", "-Lx/2-1e-9","-Lx/2+1e-9","-Ly/2-1e-9","Ly/2+1e-9","-1e-9","Lz+1e-9");
    box("right","Lx/2-1e-9","Lx/2+1e-9","-Ly/2-1e-9","Ly/2+1e-9","-1e-9","Lz+1e-9");
    box("bottom","-Lx/2-1e-9","Lx/2+1e-9","-Ly/2-1e-9","-Ly/2+1e-9","-1e-9","Lz+1e-9");
    box("top","-Lx/2-1e-9","Lx/2+1e-9","Ly/2-1e-9","Ly/2+1e-9","-1e-9","Lz+1e-9");
    union("faces", new String[]{"front","back"});
    union("sides", new String[]{"left","right","bottom","top"});
    model.component("comp1").variable().create("heat");
    model.component("comp1").variable("heat").set("xEntry","x-z*tan(betaPump)","Back-traced entrance coordinate");
    model.component("comp1").variable("heat").set("Qpump",
      "if(thetaPump==0 || abs(xEntry)<=Lx/2,etaHeat*alpha*transPump*2*P/(pi*w^2)*cosAir/cosYAG*"+
      "exp(-2*(((xEntry-xPump)/wxFace)^2+((y-yPump)/w)^2)-alpha*z/cosYAG),0[W/m^3])",
      "Front-incident refracted Gaussian bulk heat source");
    model.component("comp1").material().create("eryag", "Common");
    model.component("comp1").material("eryag").label("3 at.% Er:YAG (engineering constants)");
    model.component("comp1").material("eryag").propertyGroup("def").set("thermalconductivity",
      new String[]{"kYAG","0","0","0","kYAG","0","0","0","kYAG"});
    model.component("comp1").material("eryag").propertyGroup("def").set("density","rhoYAG");
    model.component("comp1").material("eryag").propertyGroup("def").set("heatcapacity","cpYAG");
    model.component("comp1").physics().create("ht", "HeatTransfer", "geom1");
    model.component("comp1").physics("ht").feature("init1").set("Tinit","T0");
    model.component("comp1").physics("ht").create("source","HeatSource",3);
    model.component("comp1").physics("ht").feature("source").selection().all();
    model.component("comp1").physics("ht").feature("source").set("Q0","Qpump");
    flux("contact","sides","hContact");
    flux("air","faces","hAir");
    model.component("comp1").mesh().create("mesh1");
    model.component("comp1").mesh("mesh1").feature("size").set("custom",true);
    model.component("comp1").mesh("mesh1").feature("size").set("hmax","0.6[mm]");
    model.component("comp1").mesh("mesh1").feature("size").set("hmin","w/12");
    model.component("comp1").mesh("mesh1").feature("size").set("hgrad",1.3);
    model.component("comp1").mesh("mesh1").create("coreSize","Size");
    model.component("comp1").mesh("mesh1").feature("coreSize").selection().named("geom1_core_dom");
    model.component("comp1").mesh("mesh1").feature("coreSize").set("custom",true);
    model.component("comp1").mesh("mesh1").feature("coreSize").set("hmaxactive",true);
    model.component("comp1").mesh("mesh1").feature("coreSize").set("hminactive",true);
    model.component("comp1").mesh("mesh1").feature("coreSize").set("hmin","w/12");
    model.component("comp1").mesh("mesh1").create("tet","FreeTet");
  }

  private static void box(String tag, String... bounds) {
    model.component("comp1").selection().create(tag,"Box");
    model.component("comp1").selection(tag).set("entitydim",2);
    model.component("comp1").selection(tag).set("condition","inside");
    String[] keys={"xmin","xmax","ymin","ymax","zmin","zmax"};
    for (int i=0;i<6;i++) model.component("comp1").selection(tag).set(keys[i],bounds[i]);
  }
  private static void union(String tag, String[] input) {
    model.component("comp1").selection().create(tag,"Union");
    model.component("comp1").selection(tag).set("entitydim",2);
    model.component("comp1").selection(tag).set("input",input);
  }
  private static void flux(String tag, String selection, String coefficient) {
    model.component("comp1").physics("ht").create(tag,"HeatFluxBoundary",2);
    model.component("comp1").physics("ht").feature(tag).selection().named(selection);
    model.component("comp1").physics("ht").feature(tag).set("HeatFluxType","ConvectiveHeatFlux");
    model.component("comp1").physics("ht").feature(tag).set("h",coefficient);
    model.component("comp1").physics("ht").feature(tag).set("Text","T0");
  }
  private static void mesh(String coreMaximum) {
    model.component("comp1").mesh("mesh1").feature("coreSize").set("hmax",coreMaximum);
    model.component("comp1").mesh("mesh1").run();
  }
  private static void solutionDataset(String tag, String solution) {
    model.result().dataset().create(tag,"Solution");
    model.result().dataset(tag).set("solution",solution);
  }
  private static void operators() {
    for (String tag : new String[]{"vol","side","face"}) {
      model.component("comp1").cpl().create(tag,"Integration");
      model.component("comp1").cpl(tag).set("opname",tag);
      if (tag.equals("vol")) model.component("comp1").cpl(tag).selection().all();
      else {
        model.component("comp1").cpl(tag).selection().geom("geom1",2);
        model.component("comp1").cpl(tag).selection().named(tag.equals("side")?"sides":"faces");
      }
      model.component("comp1").cpl(tag).set("intorder",6);
    }
    model.component("comp1").cpl().create("maxT","Maximum");
    model.component("comp1").cpl("maxT").set("opname","maxT");
    model.component("comp1").cpl("maxT").selection().all();
    model.component("comp1").cpl().create("minT","Minimum");
    model.component("comp1").cpl("minT").set("opname","minT");
    model.component("comp1").cpl("minT").selection().all();
  }
  private static double[] metrics(String dataset) {
    if (!Arrays.asList(model.result().numerical().tags()).contains("metrics"))
      model.result().numerical().create("metrics","Global");
    model.result().numerical("metrics").set("data",dataset);
    model.result().numerical("metrics").set("expr",new String[]{
      "comp1.maxT(T)","comp1.minT(T)","comp1.vol(comp1.Qpump)",
      "comp1.side(hContact*(T-T0))+comp1.face(hAir*(T-T0))","comp1.vol(T)/comp1.vol(1)"});
    double[][][] values=model.result().numerical("metrics").getData();
    double[] result=new double[values.length];
    for (int i=0;i<result.length;i++) result[i]=values[i][values[i].length-1][0];
    return result;
  }
  private static String timeList(double end) {
    return "range(0,0.02,0.2) range(0.3,0.1,2) range(2.5,0.5,10) range(11,1,"+end+")";
  }
  private static void saveTable(String tag,String[] headers,double[][] rows) {
    model.result().table().create(tag,"Table");
    model.result().table(tag).setColumnHeaders(headers);
    model.result().table(tag).setTableData(rows);
    model.result().table(tag).save(output.resolve(tag+".txt").toString());
  }
  private static void exportHistory() throws Exception {
    model.result().numerical().create("history","Global");
    model.result().numerical("history").set("data","timeData");
    model.result().numerical("history").set("expr",new String[]{"t","comp1.maxT(T)",
      "comp1.vol(T)/comp1.vol(1)","comp1.vol(rhoYAG*cpYAG*(T-T0))"});
    double[][][] data=model.result().numerical("history").getData();
    double[][] rows=new double[data[0].length][4];
    for(int i=0;i<rows.length;i++) for(int j=0;j<4;j++) rows[i][j]=data[j][i][0];
    saveTable("thermal_history",new String[]{"time_s","Tmax_K","Tmean_K","stored_energy_J"},rows);
  }
  private static void exportFields() throws Exception {
    for (int plane=0;plane<3;plane++) {
      String name=new String[]{"front_xy","middle_xy","longitudinal_xz"}[plane];
      model.result().export().create(name,"Data");
      model.result().export(name).set("data","steadyData");
      model.result().export(name).set("expr",new String[]{"x/1[mm]","y/1[mm]","z/1[mm]","T"});
      model.result().export(name).set("includecoords",false);
      model.result().export(name).set("header",true);
      model.result().export(name).set("location","grid");
      model.result().export(name).set("gridx3",clustered("x"));
      model.result().export(name).set("gridy3",plane==2?"yPump":clustered("y"));
      model.result().export(name).set("gridz3",plane==2?"range(0,Lz/80,Lz)":(plane==0?"0":"Lz/2"));
      model.result().export(name).set("filename",output.resolve(name+".txt").toString());
      model.result().export(name).run();
    }
    exportPeak();
  }
  private static void exportPeak() {
    if (Arrays.asList(model.result().numerical().tags()).contains("peak"))
      model.result().numerical().remove("peak");
    model.result().numerical().create("peak","MaxVolume");
    model.result().numerical("peak").set("data","steadyData");
    model.result().numerical("peak").selection().all();
    model.result().numerical("peak").set("expr","T");
    model.result().numerical("peak").set("includepos",true);
    model.result().table().create("hotspot_raw","Table");
    model.result().numerical("peak").set("table","hotspot_raw");
    model.result().numerical("peak").setResult();
    model.result().table("hotspot_raw").save(output.resolve("hotspot_raw.txt").toString());
  }
  private static String clustered(String axis) {
    // Uniform spacing in asinh coordinates concentrates samples near the beam.
    String pos=axis+"Pump", length="L"+axis;
    // Use exact outer coordinates so that a face or corner remains in the grid.
    StringJoiner grid=new StringJoiner(" ");
    grid.add("-"+length+"/2");
    for (int i=1;i<200;i++)
      grid.add(pos+"+scale"+axis+"*sinh(start"+axis+"+(end"+axis+"-start"+axis+")*"+i+"/200)");
    return grid.add(length+"/2").toString();
  }
  private static void plots(double maximum) {
    for (String tag:new String[]{"frontCut","midCut","longCut"}) {
      model.result().dataset().create(tag,"CutPlane");
      model.result().dataset(tag).set("data","steadyData");
      model.result().dataset(tag).set("quickplane",tag.equals("longCut")?"zx":"xy");
      model.result().dataset(tag).set(tag.equals("longCut")?"quicky":"quickz",
        tag.equals("longCut")?"yPump":(tag.equals("midCut")?"Lz/2":"0"));
    }
    model.result().create("temperature3D","PlotGroup3D");
    model.result("temperature3D").label("Whole crystal and internal plane | T (K)");
    model.result("temperature3D").set("data","steadyData");
    surface("temperature3D","outer",null,maximum);
    model.result("temperature3D").feature("outer").create("seeInside","Transparency");
    model.result("temperature3D").feature("outer").feature("seeInside").set("transparency",0.65);
    surface("temperature3D","internal","longCut",maximum);
    for (String tag:new String[]{"frontCut","midCut","longCut"}) {
      String plot=tag+"Plot";
      model.result().create(plot,"PlotGroup2D");
      model.result(plot).set("data",tag);
      model.result(plot).label(tag.equals("midCut")?"Top view | whole crystal midplane | T (K)":tag+" | T (K)");
      surface(plot,"temperature",null,maximum);
    }
    model.result().create("heatingCurve","PlotGroup1D");
    model.result("heatingCurve").set("data","timeData");
    model.result("heatingCurve").label("Heat accumulation | Tmax and volume mean");
    model.result("heatingCurve").create("temperatures","Global");
    model.result("heatingCurve").feature("temperatures").set("expr",
      new String[]{"comp1.maxT(T)","comp1.vol(T)/comp1.vol(1)"});
    model.result("heatingCurve").feature("temperatures").set("unit",new String[]{"K","K"});
  }
  private static void surface(String plot,String tag,String dataset,double max) {
    model.result(plot).create(tag,"Surface");
    model.result(plot).feature(tag).set("expr","T");
    model.result(plot).feature(tag).set("unit","K");
    if(dataset!=null)model.result(plot).feature(tag).set("data",dataset);
    model.result(plot).feature(tag).set("colortable","RainbowLight");
    model.result(plot).feature(tag).set("rangecoloractive",true);
    model.result(plot).feature(tag).set("rangecolormin",value("T0"));
    model.result(plot).feature(tag).set("rangecolormax",max);
  }
  private static void exportValidation(double[] coarse,double[] fine,double convergence,
      double balance,double dark,double end,double[] finalTime) throws Exception {
    String[] names={"T0","coarse_Tmax","steady_Tmax","steady_Tmin","steady_Tmean",
      "heat_integral","heat_analytic","boundary_heat_loss","steady_balance_relative",
      "mesh_peak_rise_change","zero_power_max_error","time_end","transient_final_Tmax",
      "transient_steady_rise_difference","xPump_mm","yPump_mm","theta_air_deg","beta_crystal_deg"};
    double[][] values={{value("T0"),coarse[0],fine[0],fine[1],fine[4],fine[2],value("PheatExact"),
      fine[3],balance,convergence,dark,end,finalTime[0],
      Math.abs(finalTime[0]-fine[0])/(fine[0]-value("T0")),value("xPump")*1000,value("yPump")*1000,
      value("thetaPump/1[deg]"),value("betaPump/1[deg]")}};
    saveTable("validation",names,values);
  }
}
